"""Identity, physical coordinates and section-local kNN for GSE343246."""
import csv
import re
from functools import lru_cache
from pathlib import Path

MANIFEST = Path(__file__).resolve().parent / "data" / "spatial_section_manifest.csv"
SECTIONS = ("250603WC1R", "250603WC1L", "250603WP1R",
            "250603WP1L", "250603HP1R", "250603HP1L")


def compact(value):
    return re.sub(r"[\s_-]+", "", str(value).strip().casefold())


GROUPS = {
    "WC": {"wc", "wtpbs"},
    "WP": {"wp", "wtpapain"},
    "HP": {"hp", "has2+/papain", "has2heteropapain", "has2hetpapain",
           "has2heterozygouspapain", "has2(+/)papain", "has2(+/−)papain"},
}


def geo_identity(title):
    """Read only explicit group and laterality information in a GEO title."""
    t = compact(title.replace("−", "-").replace("±", "+/-"))
    for side in ("left", "right"):
        for ending in (side + "lung", side):
            if t.endswith(ending):
                group_text = t[:-len(ending)]
                for group, aliases in GROUPS.items():
                    if group_text in aliases:
                        return group, side
    raise ValueError(f"Unrecognized GEO title {title!r}; verify the group and side against the sample record")


@lru_cache(maxsize=1)
def manifest():
    with MANIFEST.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    if len(rows) != len(SECTIONS):
        raise ValueError("Expected exactly six rows in the section manifest")
    for i, (row, name) in enumerate(zip(rows, SECTIONS), 1):
        fixed = (str(i), name, name[6:8], {"L": "left", "R": "right"}[name[-1]],
                 f"038-1_{i}_rna_cnt_ith_dl10.h5ad")
        if tuple(row[k] for k in ("file_number", "section", "group", "side", "archive_h5ad")) != fixed:
            raise ValueError(f"Conflicting archive identity in manifest row {i}")
        if geo_identity(row["geo_title"]) != (row["group"], row["side"]):
            raise ValueError(f"Conflicting GEO title for {name}")
        if not re.fullmatch(r"GSM\d+", row["geo_accession"]):
            raise ValueError(f"Invalid GEO accession for {name}")
    if len({row["geo_accession"] for row in rows}) != len(rows):
        raise ValueError("Duplicate GEO accession in section manifest")
    return {row["section"]: row for row in rows}


def check_filename(filename, row):
    for gsm in re.findall(r"GSM\d+", filename.upper()):
        if gsm != row["geo_accession"]:
            raise ValueError(f"{filename}: GSM disagrees with manifest for {row['section']}")
    for number in re.findall(r"038-1_(\d+)_rna_cnt_ith_dl10", filename, re.I):
        if number != row["file_number"]:
            raise ValueError(f"{filename}: file number disagrees with section {row['section']}")


def input_file(directory, row):
    """Use a recorded archive name or a GEO filename that explicitly identifies the GSM."""
    directory = Path(directory)
    gsm = row["geo_accession"]
    local = directory / row["archive_h5ad"]
    found = set(p for p in directory.glob("*.h5ad") if p.is_file() and
                gsm in re.findall(r"GSM\d+", p.name.upper()))
    if local.is_file():
        found.add(local)
    found = sorted(found)
    if len(found) != 1:
        raise ValueError(f"{row['section']}: expected one decompressed H5AD named "
                         f"{local.name} or containing {gsm}; found {found}. "
                         "Extract .gz first and keep one copy per section.")
    check_filename(found[0].name, row)
    return found[0]


def validate_labels(obs, name):
    """Check earlier labels, including informative observation IDs, before any assignment."""
    import pandas as pd

    row = manifest()[name]
    title = row["geo_title"]
    side = row["side"]
    labels = {compact(name), row["file_number"], "sample" + row["file_number"]}
    if row["geo_accession"]:
        labels.add(compact(row["geo_accession"]))
    if title:
        labels.add(compact(title))
    keys = {k: labels for k in ("sample", "sample_name", "sample_id", "section", "section_id")}
    keys.update({k: GROUPS[row["group"]] for k in ("group", "Group")})
    keys.update({k: {side, side[0], side + "lung"} for k in ("side", "laterality")})
    keys.update({k: {compact(row["geo_accession"])} for k in ("geo_accession", "gsm", "GSM")})
    for key, accepted in keys.items():
        if key not in obs:
            continue
        for value in pd.unique(obs[key]):
            if pd.isna(value) or not str(value).strip() or compact(value) not in accepted:
                raise ValueError(f"{name}: conflicting or unverified {key}={value!r}; check the source file")
    index_ids = obs.index.astype(str).str.extract(r"(?i)^sample(\d+)_cell", expand=False).dropna()
    if len(index_ids) and set(index_ids) != {row["file_number"]}:
        raise ValueError(f"{name}: sample number in observation IDs disagrees with manifest")


def coordinates_um(adata):
    """Select the physical coordinate source and record its units for downstream readers."""
    import numpy as np

    pair = ["centroid_x_um", "centroid_y_um"]
    unit = str(adata.uns.get("spatial_units", "")).strip().casefold().replace("μ", "u").replace("µ", "u")
    um = unit in {"um", "micrometer", "micrometers", "micrometre", "micrometres"}
    present = [key in adata.obs for key in pair]
    if any(present):
        if not all(present):
            raise ValueError("Both centroid_x_um and centroid_y_um are required")
        xy = adata.obs[pair].to_numpy(dtype=float)
        if um and "spatial" in adata.obsm:
            old = np.asarray(adata.obsm["spatial"], dtype=float)
            if old.shape != xy.shape or not np.allclose(old, xy, atol=1e-6, rtol=1e-7):
                raise ValueError("Two coordinate sources declared in micrometers disagree")
    elif um and "spatial" in adata.obsm:
        xy = np.asarray(adata.obsm["spatial"], dtype=float)
    else:
        raise ValueError("Micrometer coordinates required: supply centroid_x_um/centroid_y_um, "
                         "or obsm['spatial'] with source-documented uns['spatial_units']='um'.")
    if xy.shape != (adata.n_obs, 2) or not np.isfinite(xy).all():
        raise ValueError("Expected one finite micrometer (x, y) pair per observation")
    adata.obsm["spatial"] = xy
    adata.uns["spatial_units"] = "um"
    return xy


def section_weights(section, k=6):
    """Directed, row-normalized Euclidean kNN; exclude self and discard any cached graph."""
    import numpy as np
    from sklearn.neighbors import NearestNeighbors
    from spatial_inputs import sample_column

    key = sample_column(section.obs)
    if section.obs[key].nunique() != 1 or section.n_obs <= k:
        raise ValueError(f"A single section with at least {k + 1} observations is required")
    xy = coordinates_um(section)
    graph = NearestNeighbors(n_neighbors=k).fit(xy).kneighbors_graph(mode="connectivity")
    if (np.diff(graph.indptr) != k).any() or graph.diagonal().any():
        raise ValueError("Section graph must contain exactly k other observations per row")
    return graph / k
