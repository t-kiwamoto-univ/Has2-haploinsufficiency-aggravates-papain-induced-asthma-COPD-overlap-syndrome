"""Read the recorded marker definitions and reconcile observation-column names."""
import json
from pathlib import Path


def read_marker_dictionary(path):
    with Path(path).open(encoding="utf-8-sig") as handle:
        groups = json.load(handle)
    if not isinstance(groups, dict) or not groups:
        raise ValueError(f"{path}: expected a nonempty object mapping annotation labels to gene lists")
    for label, genes in groups.items():
        if (not label.strip() or not isinstance(genes, list) or not genes
                or not all(isinstance(g, str) and g.strip() for g in genes)):
            raise ValueError(f"{path}: invalid marker list for {label!r}")
    return groups


def observation_column(obs, canonical, alias, alternatives=()):
    keys = [key for key in (canonical, alias) if key in obs]
    if not keys:
        keys = [key for key in alternatives if key in obs][:1]
    if not keys:
        raise KeyError(f"Missing {canonical!r} (accepted names: {', '.join((canonical, alias, *alternatives))})")
    values = obs[keys[0]].astype("string")
    if values.isna().any() or values.str.strip().eq("").any():
        raise ValueError(f"Empty observation labels in {keys[0]!r}")
    for key in keys[1:]:
        other = obs[key].astype("string")
        if other.isna().any() or not values.eq(other).fillna(False).all():
            raise ValueError(f"Conflicting observation columns {keys[0]!r} and {key!r}; inspect the archived labels")
    return keys[0]


def sample_column(obs):
    from spatial_sections import manifest, validate_labels

    key = observation_column(obs, "sample_name", "sample")
    for name, group in obs.groupby(key, observed=True, sort=False):
        if name not in manifest():
            raise ValueError(f"Unknown archived section {name!r}")
        validate_labels(group, name)
    return key


def cell_column(obs, alternatives=()):
    return observation_column(obs, "cell_type_individual", "cell_type", alternatives)


# Section IDs in the submitted six-section spatial study.
STUDY_SECTIONS = (
    "250603WC1L", "250603WC1R", "250603WP1L",
    "250603WP1R", "250603HP1L", "250603HP1R",
)


def require_sections(labels, expected=STUDY_SECTIONS):
    missing = sorted(set(expected) - set(labels))
    if missing:
        raise ValueError("Missing required lung section(s): " + ", ".join(missing))


def required_genes(names, genes):
    """Return the unambiguous measured feature for every required symbol."""
    lookup = {}
    for name in names:
        lookup.setdefault(str(name).casefold(), []).append(name)
    resolved = {}
    for gene in genes:
        hits = lookup.get(gene.casefold(), [])
        if len(hits) != 1:
            problem = "Missing" if not hits else "Ambiguous"
            raise ValueError(f"{problem} required gene {gene!r} in the expression matrix")
        resolved[gene] = hits[0]
    return resolved


def expression_source(adata):
    return adata.raw if adata.raw is not None else adata


def normalized_overlay_expression(crop, gene):
    import numpy as np
    from scipy import sparse

    source = expression_source(crop)
    feature = required_genes(source.var_names, [gene])[gene]
    if crop.n_obs == 0:
        raise ValueError("Cannot normalize expression in an empty region")
    x = source[:, feature].X
    values = np.asarray(x.toarray() if sparse.issparse(x) else x).ravel()
    if not np.isfinite(values).all():
        raise ValueError(f"Non-finite expression for {gene!r} in the selected region")
    values = np.maximum(values, 0)
    peak = values.max()
    return values / peak if peak > 0 else values


OVERLAY_REGIONS = [
    {'smp': '250603WC1L', 'group': 'WT-PBS', 'name': 'Peribronchial', 'x': [1100, 1350], 'y': [500, 750], 'marker': 'Scgb1a1'},
    {'smp': '250603WC1L', 'group': 'WT-PBS', 'name': 'Alveolar', 'x': [250, 500], 'y': [1250, 1500], 'marker': 'Sftpa1'},
    {'smp': '250603WP1R', 'group': 'WT-Papain', 'name': 'Peribronchial', 'x': [1750, 2000], 'y': [250, 500], 'marker': 'Scgb1a1'},
    {'smp': '250603WP1R', 'group': 'WT-Papain', 'name': 'Alveolar', 'x': [850, 1100], 'y': [900, 1150], 'marker': 'Sftpa1'},
    {'smp': '250603HP1L', 'group': 'Has2+/- Papain', 'name': 'Peribronchial', 'x': [300, 550], 'y': [950, 1200], 'marker': 'Scgb1a1'},
    {'smp': '250603HP1L', 'group': 'Has2+/- Papain', 'name': 'Alveolar', 'x': [1500, 1750], 'y': [250, 500], 'marker': 'Sftpa1'}
]


def overlay_regions(adata, sample_key, regions, genes, audit_path):
    """Validate prerequisites before writing and keep one count for every planned ROI."""
    import numpy as np
    import pandas as pd

    labels = adata.obs[sample_key].to_numpy()
    require_sections(labels, [r["smp"] for r in regions])
    required_genes(expression_source(adata).var_names,
                   [*genes, *(r["marker"] for r in regions)])
    from spatial_sections import coordinates_um
    xy = coordinates_um(adata)
    records, selections = [], []
    for r in regions:
        section_idx = np.flatnonzero(labels == r["smp"])
        coords = xy[section_idx, :2]
        if not np.isfinite(coords).all():
            raise ValueError(f"Non-finite spatial coordinates in section {r['smp']}")
        xmin, xmax = r["x"]
        ymin, ymax = r["y"]
        inside = ((coords[:, 0] >= xmin) & (coords[:, 0] <= xmax)
                  & (coords[:, 1] >= ymin) & (coords[:, 1] <= ymax))
        selected = section_idx[inside]
        selections.append(selected)
        records.append(dict(section=r["smp"], group=r["group"], region=r["name"],
                            x_min=xmin, x_max=xmax, y_min=ymin, y_max=ymax,
                            n_section=len(section_idx), n_region=len(selected),
                            status="observed" if len(selected) else "not_estimable",
                            reason="" if len(selected) else "no_observations_in_roi"))
    pd.DataFrame(records).to_csv(audit_path, index=False)
    return selections


def mark_empty_overlay(axes, region):
    for ax in axes:
        ax.set_axis_off()
    axes[0].text(0.5, 0.5, f"{region['smp']}\n{region['name']}\nNot estimable\n0 observations in ROI",
                 ha="center", va="center", transform=axes[0].transAxes)
