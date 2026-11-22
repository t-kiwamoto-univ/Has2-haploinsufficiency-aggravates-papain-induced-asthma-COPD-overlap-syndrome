"""Verify the reported Table S8 row and the dimensions of the manuscript panels."""
import argparse
import csv
import hashlib
import math
from pathlib import Path

from PIL import Image

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("output_dir", type=Path)
parser.add_argument("--exact-pixels", action="store_true",
                    help="also require the RGB pixels of the submitted Figure 6A-C")
args = parser.parse_args()
reference = Path(__file__).resolve().parent / "reference"
analysis = "HAS2 only, corrected sample sizes and unambiguous sites"

def revised_row(path):
    with path.open(newline="", encoding="utf-8") as stream:
        matches = [row for row in csv.DictReader(stream) if row["analysis"] == analysis]
    if len(matches) != 1:
        raise SystemExit(f"Expected one revised analysis in {path}, found {len(matches)}.")
    return matches[0]

observed = revised_row(args.output_dir / "coloc_comparison.csv")
expected = revised_row(reference / "coloc_comparison.csv")
for key, count in (("N_eQTL", 483), ("N_GWAS", 321047), ("n_snps", 4847)):
    if int(observed[key]) != count:
        raise SystemExit(f"Mismatch in {key}: {observed[key]} (expected {count})")
for i in range(5):
    key = f"PP.H{i}"
    if not math.isclose(float(observed[key]), float(expected[key]), rel_tol=1e-7, abs_tol=1e-12):
        raise SystemExit(f"Mismatch in {key}: {observed[key]} (expected {expected[key]})")
with (args.output_dir / "corrected_variant_statistics.csv").open(newline="", encoding="utf-8") as stream:
    variants = list(csv.DictReader(stream))
rsids = {v["rsid"] for v in variants}
if (len(variants) != 4847 or len(rsids) != 4847 or "rs60453415" in rsids or
        {v["gene_id"] for v in variants} != {"ENSG00000170961"}):
    raise SystemExit("The retained HAS2 variants do not match the revised analysis.")
top = max(variants, key=lambda row: float(row["SNP.PP.H4"]))
if top["rsid"] != "rs4349988" or round(float(top["SNP.PP.H4"]), 3) != 0.038:
    raise SystemExit("The highest conditional SNP probability differs from the caption.")
with Image.open(args.output_dir / "Figure_6ABC_manuscript.png") as image:
    if image.size != (3472, 1627):
        raise SystemExit(f"Unexpected Figure 6A-C dimensions: {image.size}")
    if args.exact_pixels:
        digest = hashlib.sha256(image.convert("RGB").tobytes()).hexdigest()
        if digest != "3db0ce6b751caee44dc8daa44b3e38cfac1aa1305f49c10fcb41e619f6a6fbc6":
            raise SystemExit("The rendered RGB pixels differ from the submitted panels.")
        print("Figure 6A-C matches the submitted RGB pixels.")
print(f"Table S8: {len(variants):,} variants; PP.H3 = {float(observed['PP.H3']):.6f}, "
      f"PP.H4 = {float(observed['PP.H4']):.6f}.")
