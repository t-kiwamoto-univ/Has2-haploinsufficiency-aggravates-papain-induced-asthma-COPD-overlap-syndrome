"""Select the submitted Figure 6D-E outcomes from an archived MR results table."""
import argparse
import csv
from decimal import Decimal, InvalidOperation
from pathlib import Path

HERE = Path(__file__).resolve().parent
TISSUE = {
    "Fibroblasts": "Cells - Cultured fibroblasts",
    "Skeletal Muscle": "Muscle - Skeletal",
}
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("output", type=Path, help="Path for the plot-ready CSV")
parser.add_argument("--source", type=Path, default=HERE / "HAS2_All_Outcomes_with_F_stat_final.csv")
args = parser.parse_args()

with (HERE / "panels.csv").open(encoding="utf-8", newline="") as stream:
    panels = list(csv.DictReader(stream))
keys = [(TISSUE[row["tissue"]], row["dataset"]) for row in panels]
if len(keys) != len(set(keys)):
    parser.error("A tissue and GWAS ID pair occurs twice in panels.csv.")

selected = {}
with args.source.open(encoding="utf-8-sig", newline="") as stream:
    source = csv.DictReader(stream)
    required = {"exposure", "outcome", "method", "nsnp", "b", "se", "pval"}
    if missing := required.difference(source.fieldnames or []):
        parser.error("Missing source columns: " + ", ".join(sorted(missing)))
    for row in source:
        if not any(value for value in row.values()):
            continue
        label, sep, dataset = row["outcome"].rpartition("|| id:")
        if not sep or not dataset.strip():
            parser.error(f"Missing GWAS ID at source line {source.line_num}.")
        key = (row["exposure"].strip(), dataset.strip())
        if key not in keys:
            continue
        if key in selected:
            parser.error(f"Multiple source estimates for {key}.")
        if (row["method"], row["nsnp"]) != ("Wald ratio", "1"):
            parser.error(f"Expected one SNP and the Wald ratio for {key}.")
        try:
            beta, se, p = (Decimal(row[name]) for name in ("b", "se", "pval"))
        except (InvalidOperation, TypeError):
            parser.error(f"Non-numeric estimate for {key}.")
        if not all(value.is_finite() for value in (beta, se, p)) or se <= 0 or not 0 <= p <= 1:
            parser.error(f"Invalid estimate for {key}.")
        selected[key] = {"beta": row["b"], "se": row["se"], "p": row["pval"]}

if missing := set(keys).difference(selected):
    parser.error(f"Missing requested tissue and GWAS ID pairs: {sorted(missing)}")
if args.output.resolve() in {args.source.resolve(), (HERE / "panels.csv").resolve()}:
    parser.error("Use an output path different from the input files.")
args.output.parent.mkdir(parents=True, exist_ok=True)
with args.output.open("w", encoding="utf-8", newline="") as stream:
    writer = csv.DictWriter(stream, fieldnames=[*panels[0], "beta", "se", "p"], lineterminator="\n")
    writer.writeheader()
    for panel, key in zip(panels, keys):
        writer.writerow({**panel, **selected[key]})
print(f"Selected {len(selected)} Wald estimates from {args.source.name}.")
