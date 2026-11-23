"""Check archived section identities, graph degrees and the Figure S7 ROI counts."""
import argparse
from pathlib import Path

from spatial_sections import manifest


def audit_fig_s7(path):
    import anndata as ad
    import numpy as np
    from types import SimpleNamespace
    from spatial_inputs import OVERLAY_REGIONS, require_sections, sample_column
    from spatial_sections import coordinates_um, section_weights

    data = ad.read_h5ad(path, backed="r")
    try:
        key = sample_column(data.obs)
        require_sections(data.obs[key])
        xy = coordinates_um(data)
        for name in manifest():
            mask = data.obs[key].eq(name).to_numpy()
            section = SimpleNamespace(obs=data.obs.loc[mask], uns={"spatial_units": "um"},
                                      obsm={"spatial": xy[mask]}, n_obs=int(mask.sum()))
            graph = section_weights(section)
            print(f"{name}: {section.n_obs} observations, {int(np.diff(graph.indptr).min())} neighbors per row")
        counts = []
        x, y = xy.T
        for r in OVERLAY_REGIONS:
            cond = ((data.obs[key] == r["smp"]).to_numpy() & (x >= r["x"][0]) & (x <= r["x"][1])
                    & (y >= r["y"][0]) & (y <= r["y"][1]))
            counts.append(int(cond.sum()))
            print(r["smp"], r["name"], counts[-1])
        expected = [170, 526, 187, 431, 383, 399]
        if counts != expected:
            raise ValueError(f"Figure S7 differs from the archived comparison: {counts} vs {expected}")
        print("PASS: all six archived Figure S7 region counts match.")
    finally:
        data.file.close()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("h5ad", type=Path, help="Path to the archived annotated H5AD")
    audit_fig_s7(cli.parse_args().h5ad)
