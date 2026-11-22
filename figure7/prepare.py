"""Validate the OpenGWAS checkpoint and prepare both Table S3/S4 and Figure 7."""
import argparse
import csv
import math
import os
from collections import Counter
from pathlib import Path
from tempfile import NamedTemporaryFile

DEFAULT_DIR = Path(__file__).resolve().parents[1] / "data" / "screening"
CHECKPOINT = "rs34048318_rs10505411_GWAS_Checkpoint.csv"
# Order is HAS2-lowering allele, other allele on the target SNP.
ALLELES = {"rs34048318": ("A", "C"), "rs10505411": ("G", "A")}
REQUIRED = {"id", "trait", "rsid", "ea", "nea", "beta", "p"}
PHASE = ("target_a1", "target_a2", "proxy_a1", "proxy_a2")
TABLE_HEADER = ["SNP ID", "Trait", "Effect Allele (HAS2 Down)", "Non-Effect Allele",
                "Beta (HAS2 Down Effect)", "Nominal P-value", "Bonferroni P-value",
                "Bonferroni Significant", "Dataset ID"]


def write_csv(path, fields, rows):
    # Keep the previous file intact if writing, closing or replacement fails.
    stream = NamedTemporaryFile(dir=path.parent, mode="w", newline="", encoding="utf-8", delete=False)
    tmp = Path(stream.name)
    try:
        with stream:
            writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(tmp, path)
    finally:
        if tmp.exists():
            tmp.unlink()


def clean(value):
    return "" if value is None or str(value).strip().upper() in ("", "NA", "NAN") else str(value).strip()


def number(value):
    try:
        return float(value)
    except (ValueError, TypeError):
        return math.nan


def align(row, mappings):
    snp, dataset = row["rsid"], row["id"]
    if snp not in ALLELES or not dataset or not clean(row["trait"]):
        raise ValueError(f"Missing study/trait or unexpected SNP: {snp}, {dataset}")
    lower, other = ALLELES[snp]
    ea, nea = (clean(row[k]).upper() for k in ("ea", "nea"))
    if {ea, nea} != {lower, other}:
        raise ValueError(f"{snp}/{dataset}: target allele pair {ea}/{nea} is incompatible")
    target, proxy = (clean(row.get(k)) for k in ("target_snp", "proxy_snp"))
    flag = clean(row.get("proxy")).lower()
    phase = [clean(row.get(k)).upper() for k in PHASE]
    if flag in ("true", "1"):
        a, b, pa, pb = phase
        if (target != snp or not proxy.startswith("rs") or not proxy[2:].isdigit()
                or proxy == snp or {a, b} != {lower, other}
                or pa not in {"A", "C", "G", "T"} or pb not in {"A", "C", "G", "T"} or pa == pb):
            raise ValueError(f"{snp}/{dataset}: missing or incompatible proxy phase metadata")
        mapping = dict(zip((a, b), (pa, pb)))
        if mappings.setdefault((snp, proxy), mapping) != mapping:
            raise ValueError(f"{snp}/{dataset}: inconsistent phase for {proxy}")
        proxy_lower = mapping[lower]
    elif (flag in ("false", "0") and target in ("", snp)
          and proxy in ("", snp) and not any(phase)):
        proxy_lower = ""
    else:
        raise ValueError(f"{snp}/{dataset}: unresolved proxy status")
    beta = number(row["beta"])
    if not math.isfinite(beta):
        raise ValueError(f"{snp}/{dataset}: nonfinite beta")
    # The archived ea/nea and beta are already on the target alleles.
    return (beta if ea == lower else -beta), proxy_lower


def prepare(directory):
    with (directory / CHECKPOINT).open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        if not (REQUIRED | {"proxy"}).issubset(reader.fieldnames or []):
            raise ValueError("Missing checkpoint columns (including explicit proxy status)")
        records = list(reader)
    counts = Counter(row["rsid"] for row in records)
    if set(counts) != set(ALLELES):
        raise ValueError("Expected records for both target SNPs")
    seen, mappings, points, excluded = set(), {}, [], []
    tables = {snp: [] for snp in ALLELES}
    for row in records:
        snp, dataset = row["rsid"], row["id"]
        key = (snp, dataset)
        if key in seen:
            raise ValueError(f"Duplicate target SNP and study ID: {key}")
        seen.add(key)
        beta, proxy_lower = align(row, mappings)
        p = number(row["p"])
        if not math.isfinite(p) or not 0 < p <= 1:
            excluded.append(dict(rsid=snp, id=dataset, p=row["p"],
                                 reason="requires finite 0 < P <= 1 for log10 plotting"))
            continue
        adjusted = min(1.0, p * counts[snp])
        sig = adjusted < 0.05
        points.append(dict(rsid=snp, id=dataset, trait=row["trait"], aligned_beta=beta, p=p,
                           p_bonferroni=adjusted, bonf_threshold_p=0.05 / counts[snp],
                           is_bonf_sig=int(sig), proxy_snp=clean(row.get("proxy_snp")),
                           lowering_proxy_allele=proxy_lower))
        if p < 0.05:
            lower, other = ALLELES[snp]
            values = [snp, row["trait"], lower, other, f"{beta:+.3f}", f"{p:.2e}",
                      f"{adjusted:.2e}", "Yes" if sig else "No", dataset]
            tables[snp].append((p, dict(zip(TABLE_HEADER, values))))
    point_fields = ["rsid", "id", "trait", "aligned_beta", "p", "p_bonferroni",
                    "bonf_threshold_p", "is_bonf_sig", "proxy_snp", "lowering_proxy_allele"]
    write_csv(directory / "figure7_points.csv", point_fields, points)
    write_csv(directory / "figure7_exclusions.csv", ["rsid", "id", "p", "reason"], excluded)
    summary = []
    for snp, rows in tables.items():
        ordered = [row for _, row in sorted(rows, key=lambda item: item[0])]
        write_csv(directory / f"Supplemental_Table_{snp}_HAS2down_corrected.csv", TABLE_HEADER, ordered)
        subset = [point for point in points if point["rsid"] == snp]
        summary.append(dict(rsid=snp, returned=counts[snp], plotted=len(subset), nominal=len(rows),
                            bonferroni_significant=sum(p["is_bonf_sig"] for p in subset)))
    write_csv(directory / "figure7_counts.csv", list(summary[0]), summary)
    for row in summary:
        print(row)
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", type=Path, default=DEFAULT_DIR)
    prepare(parser.parse_args().directory)
