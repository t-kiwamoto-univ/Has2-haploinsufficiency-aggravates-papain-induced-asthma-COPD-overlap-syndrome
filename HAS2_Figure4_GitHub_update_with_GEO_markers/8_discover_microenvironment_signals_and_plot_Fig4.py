"""Section-level Figure 4 audit using a fixed candidate universe."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

from spatial_inputs import cell_column, sample_column

DATA = Path(__file__).resolve().parent / "data"
WP = ["250603WP1L", "250603WP1R"]
HP = ["250603HP1L", "250603HP1R"]
SAMPLES = WP + HP
TARGETS = ["alveolar adventitial fibroblast", "T regulatory cell"]


def read_candidates(path):
    # Either an archived OmniPath response in the original format, or a frozen gene list.
    if path.suffix.lower() == ".json":
        records = json.loads(path.read_text(encoding="utf-8-sig"))
        if not isinstance(records, list) or not records:
            raise ValueError("Expected the archived OmniPath JSON array of interaction records")
        genes = [row[field] for row in records for field in ("source_genesymbol", "target_genesymbol")]
    else:
        frame = pd.read_csv(path, sep="\t", dtype=str, encoding="utf-8-sig", keep_default_na=False)
        genes = frame["gene"].tolist()
    if not genes or not all(isinstance(g, str) and g.strip() for g in genes):
        raise ValueError(f"Empty or invalid gene in {path}")
    return list(dict.fromkeys(g.strip().capitalize() for g in genes))


def expression_source(adata):
    return adata.raw if adata.raw is not None else adata


def high_high(section):
    source = expression_source(section)
    hits = [g for g in source.var_names if g.upper() == "HAS2"]
    if len(hits) != 1:
        raise ValueError(f"Expected one measured Has2 feature, found {hits}")
    values = source[:, hits].X
    expr = np.asarray(values.toarray() if sparse.issparse(values) else values).reshape(-1)
    if not np.isfinite(expr).all():
        raise ValueError("Has2 expression contains non-finite values")
    expr = np.maximum(expr, 0)
    if "spatial_connectivities" not in section.obsp:
        if "spatial" not in section.obsm:
            raise ValueError("Missing both spatial coordinates and neighborhood graph")
        import squidpy as sq
        sq.gr.spatial_neighbors(section, coord_type="generic", n_neighs=6)
    weights = sparse.csr_matrix(section.obsp["spatial_connectivities"], dtype=float)
    if weights.shape != (len(expr), len(expr)) or not np.isfinite(weights.data).all() or (weights.data < 0).any():
        raise ValueError("Invalid spatial neighborhood graph")
    totals = np.asarray(weights.sum(axis=1)).ravel()
    totals[totals == 0] = 1
    lag = weights.multiply(1 / totals[:, None]).dot(expr)
    z_expr = (expr - expr.mean()) / (expr.std() + 1e-9)
    z_lag = (lag - lag.mean()) / (lag.std() + 1e-9)
    return (expr > 0) & (z_expr > 0) & (z_lag > 0)


def section_results(adata, genes=None):
    sample = sample_column(adata.obs)
    cell_type = cell_column(adata.obs)
    missing = sorted(set(SAMPLES) - set(adata.obs[sample]))
    if missing:
        raise ValueError(f"Required sections missing from the annotated dataset: {missing}")
    records = []
    means = {label: pd.DataFrame(np.nan, index=pd.Index(genes, name="gene"), columns=SAMPLES)
             for label in TARGETS} if genes is not None else {}
    for name in SAMPLES:
        section = adata[adata.obs[sample] == name].copy()
        hh = high_high(section)
        for label in TARGETS:
            annotated = section.obs[cell_type].eq(label).to_numpy(dtype=bool)
            region = hh & annotated
            count = int(region.sum())
            records.append(dict(section=name, group="WP" if name in WP else "HP",
                                side="left" if name.endswith("L") else "right", annotation=label,
                                n_section=section.n_obs, n_has2_high_high=int(hh.sum()),
                                n_annotation=int(annotated.sum()), n_intersection=count,
                                status="observed" if count else "empty_region"))
            if genes is not None and count:
                x = expression_source(section)[region, genes].X
                values = np.asarray(x.mean(axis=0)).reshape(-1)
                if not np.isfinite(values).all() or (values < 0).any():
                    raise ValueError(f"{name}, {label}: invalid mean expression; check normalization")
                means[label][name] = values
    return pd.DataFrame(records), means


def rank_candidates(frame):
    frame = frame.copy()
    frame["WP_Mean"] = frame[WP].mean(axis=1, skipna=False)
    frame["HP_Mean"] = frame[HP].mean(axis=1, skipna=False)
    frame["Log2_FC"] = np.log2((frame["HP_Mean"] + 0.001) / (frame["WP_Mean"] + 0.001))
    complete = frame[SAMPLES].notna().all(axis=1)
    consistent = frame[HP].min(axis=1, skipna=False) > frame[WP].max(axis=1, skipna=False)
    frame["Consistent_Up"] = consistent.astype("boolean").where(complete)
    eligible = frame.loc[complete & (frame["HP_Mean"] > 0.05)]
    # Ties follow feature order in the archived expression matrix.
    top = eligible.sort_values(["Consistent_Up", "Log2_FC"], ascending=False, kind="stable").head(10)
    return frame, top


def plot(top_by_label, incomplete, directory):
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharey="row", constrained_layout=True)
    for i, label in enumerate(TARGETS):
        frame = top_by_label[label]
        for j, (group, samples, color) in enumerate([("WP", WP, "#8b9dc3"), ("HP", HP, "#d98880")]):
            ax = axes[i, j]
            ax.set_title(f"{label} | {group}")
            if frame.empty:
                message = "Not estimable: empty region" if label in incomplete else "No eligible candidates"
                ax.text(0.5, 0.5, message, transform=ax.transAxes, ha="center")
                ax.set_xticks([])
                continue
            positions = np.arange(len(frame))
            ax.bar(positions, frame[group + "_Mean"], color=color)
            for name, marker in zip(samples, ["o", "^"]):
                ax.scatter(positions, frame[name], marker=marker, color="black", s=20,
                           label="Left section" if name.endswith("L") else "Right section")
            ax.set_xticks(positions, frame.index, rotation=45, ha="right")
            ax.set_ylabel("Mean expression")
            ax.legend()
    for extension in ["png", "pdf"]:
        fig.savefig(directory / f"Figure4_section_audit.{extension}", dpi=300)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adata", type=Path, default=DATA / "038-1_annotated_final.h5ad")
    parser.add_argument("--candidates", type=Path, default=DATA / "figure4_candidates.tsv")
    parser.add_argument("--counts-only", action="store_true", help="Inspect region sizes without using a candidate list")
    parser.add_argument("--output-dir", type=Path, help="A new or empty directory")
    args = parser.parse_args()
    if not args.adata.is_file():
        parser.error(f"Annotated H5AD missing: {args.adata}")
    if not args.counts_only and not args.candidates.is_file():
        parser.error(f"Fixed candidate list missing: {args.candidates}")
    directory = args.output_dir or DATA / ("Figure4_counts" if args.counts_only else "Figure4_reanalysis")
    if directory.exists() and (not directory.is_dir() or any(directory.iterdir())):
        parser.error(f"Output directory must be new or empty: {directory}")
    candidates = None if args.counts_only else read_candidates(args.candidates)
    from anndata import read_h5ad
    adata = read_h5ad(args.adata)
    measured = list(expression_source(adata).var_names)
    genes = None
    if candidates is not None:
        universe = set(candidates)
        genes = [g for g in measured if g.capitalize() in universe]
        if not genes or len({g.capitalize() for g in genes}) != len(genes):
            raise ValueError("Candidate/feature matching is empty or ambiguous")
    counts, means = section_results(adata, genes)
    directory.mkdir(parents=True, exist_ok=True)
    counts.to_csv(directory / "section_counts.csv", index=False)
    source_info = {
        "annotated_file": args.adata.name,
        "expression_matrix": "raw.X" if adata.raw is not None else "X",
        "sample_column": sample_column(adata.obs),
        "annotation_column": cell_column(adata.obs),
        "mode": "counts_only" if args.counts_only else "full",
    }
    if candidates is not None:
        source_info.update(candidate_file=args.candidates.name,
                           candidate_sha256=hashlib.sha256(args.candidates.read_bytes()).hexdigest(),
                           supplied_unique_symbols=len(candidates), matched_features=len(genes))
    (directory / "run_inputs.json").write_text(json.dumps(source_info, indent=2) + "\n", encoding="utf-8")
    incomplete = set(counts.loc[counts.n_intersection == 0, "annotation"])
    if incomplete:
        print("Four-section ranking not estimable for: " + ", ".join(sorted(incomplete)))
    if genes is not None:
        matched = {g.capitalize(): g for g in genes}
        pd.DataFrame({"candidate": candidates, "measured_feature": [matched.get(c) for c in candidates]}).to_csv(
            directory / "candidate_coverage.csv", index=False, na_rep="NA")
        top_by_label = {}
        for label, frame in means.items():
            all_genes, top_by_label[label] = rank_candidates(frame)
            suffix = label.replace(" ", "_")
            all_genes.to_csv(directory / f"All_candidates_{suffix}.csv", na_rep="NA")
            top_by_label[label].to_csv(directory / f"Top10_LR_Signals_{suffix}.csv", na_rep="NA")
        plot(top_by_label, incomplete, directory)
    print(f"Results: {directory}")


if __name__ == "__main__":
    main()
