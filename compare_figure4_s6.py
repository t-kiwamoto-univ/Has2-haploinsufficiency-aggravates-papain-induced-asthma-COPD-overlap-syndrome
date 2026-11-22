"""Compare fresh rankings and expression estimates with the printed Table S6."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def compare(reference, directory):
    errors = []
    for annotation, rows in reference.groupby("annotation", sort=False):
        filename = "Top10_LR_Signals_" + annotation.replace(" ", "_") + ".csv"
        new = pd.read_csv(directory / filename)
        expected = rows.sort_values("rank")
        if new["gene"].tolist() != expected["gene"].tolist():
            errors.append(f"{annotation}: top genes/order differ; observed {new['gene'].tolist()}")
        for gene, row in expected.set_index("gene").iterrows():
            matched = new[new["gene"] == gene]
            if len(matched) != 1:
                continue
            for key in expected.columns:
                if key in ("rank", "gene", "annotation"):
                    continue
                original = float(row[key])
                estimate = float(matched.iloc[0][key])
                # Table S6 reports expression to three decimals and log2 FC to two.
                margin = 0.005 if key == "Log2_FC" else 0.0005
                if not np.isfinite(estimate) or abs(estimate - original) > margin + 1e-12:
                    errors.append(f"{annotation} | {gene} | {key}: S6 {original}, recomputed {estimate}")
    return errors


def main():
    root = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=root / "data" / "Figure4_reanalysis")
    args = parser.parse_args()
    reference = pd.read_csv(root / "figure4_reference" / "table_s6_reported.csv")
    errors = compare(reference, args.results)
    if errors:
        raise SystemExit("\n".join(errors))
    print("MATCH: both ordered lists and all reported values agree within Table S6 display precision.")


if __name__ == "__main__":
    main()
