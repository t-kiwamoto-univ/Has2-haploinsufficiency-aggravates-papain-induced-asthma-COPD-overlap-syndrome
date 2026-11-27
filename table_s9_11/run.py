"""Archive check and restartable exports for the 11 additional Table S9 outcomes."""
import argparse
import csv
import hashlib
import io
import json
import math
import os
import re
from pathlib import Path
import sqlite3
import subprocess
import sys
import tempfile
import time
from contextlib import closing

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
RFILE = ROOT / "TableS9_MR_Additional_11_Outcomes.r"
TISSUES = ("Cells - Cultured fibroblasts", "Muscle - Skeletal")
AUDIT = ("gwas_id", "tissue", "clumped_target_snps", "returned_snps", "retained_snps", "retained_proxy_pairs",
         "decision", "stage", "reason")
EST = ("exposure", "outcome", "method", "nsnp", "b", "se", "pval", "or", "or_lci95",
       "or_uci95", "R2", "F_statistic", "id.exposure", "id.outcome", "SNP")
ARCHIVE_FIELDS = ("gwas_id", "trait", "tissue", "decision", "stage", "reason", "retained_snp",
                  "beta", "se", "pval")
ARCHIVE_NAME = "submitted_22_decisions.csv"


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def write_atomic(path, content):
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as stream:
        tmp = Path(stream.name)
    try:
        with tmp.open("wb") as stream:
            stream.write(content)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(tmp, path)
    finally:
        if tmp.exists():
            tmp.unlink()


def csv_bytes(fields, rows):
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fields, lineterminator="\n")
    writer.writeheader()
    writer.writerows({k: row[k] for k in fields} for row in rows)
    return stream.getvalue().encode("utf-8")


def outcome_list():
    rows = read_rows(HERE / "outcomes.csv")
    ids = {r["id"]: r["trait"] for r in rows}
    if len(rows) != 11 or len(ids) != 11 or not all(ids) or not all(ids.values()):
        raise ValueError("Expected 11 named and distinct GWAS IDs.")
    return ids


def archive_table():
    ids = outcome_list()
    lookup = {}
    for row in read_rows(ROOT / "figure6de" / "HAS2_All_Outcomes_with_F_stat_final.csv"):
        if not row["outcome"].strip():
            continue
        _, sep, study = row["outcome"].rpartition("|| id:")
        if not sep:
            raise ValueError("Archived row lacks a study ID.")
        if study not in ids:
            continue
        key = (study, row["exposure"])
        if row["exposure"] not in TISSUES or key in lookup or (row["method"], row["nsnp"]) != ("Wald ratio", "1"):
            raise ValueError(f"Unexpected or duplicate archived estimate for {key}")
        lookup[key] = row
    output = []
    for study, trait in ids.items():
        for tissue in TISSUES:
            row = lookup.get((study, tissue), {})
            output.append(dict(gwas_id=study, trait=trait, tissue=tissue,
                               decision="reported" if row else "not_reported",
                               stage="estimation" if row else "unverified",
                               reason="" if row else "unverified", retained_snp="",
                               beta=row.get("b", ""), se=row.get("se", ""), pval=row.get("pval", "")))
    return csv_bytes(ARCHIVE_FIELDS, output)


def version_signature(input_csv, versions):
    files = (input_csv, RFILE, ROOT / "mr_association_probe.R", HERE / "run.py", HERE / "outcomes.csv")
    signature = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    signature["R_and_packages"] = versions
    return json.dumps(signature, sort_keys=True)


def failed_pair(study, tissue, stage, reason):
    return dict(gwas_id=study, tissue=tissue, clumped_target_snps="", returned_snps="", retained_snps="", retained_proxy_pairs="",
                decision="failed", stage=stage, reason=reason)


def error_reason(exc):
    detail = exc.stderr or ""
    for code in (401, 403, 429, 500, 502, 503, 504):
        if re.search(rf"(?<!\d){code}(?!\d)", detail):
            return f"HTTP_{code}"
    if "Conflicting or nonfinite instrument strengths" in detail:
        return "conflicting_or_nonfinite_F_statistic"
    if "Conflicting eQTL effects" in detail:
        return "conflicting_exposure_coefficients"
    if "Association probe disagrees" in detail:
        return "extractor_and_followup_probe_disagree"
    if "allowance" in detail.lower():
        return "HTTP_429"
    if "OPENGWAS_JWT" in detail:
        return "check_credentials"
    return "worker_error"


def validate(study, audits, estimates):
    if [r["tissue"] for r in audits] != list(TISSUES):
        raise ValueError("Expected one decision for each of the two tissues.")
    reported = {x["tissue"] for x in audits if x["decision"] == "included"}
    if reported != {e["exposure"] for e in estimates}:
        raise ValueError("Decisions and estimates disagree.")
    for row in audits:
        if (not set(AUDIT).issubset(row) or row["gwas_id"] != study or
                row["decision"] not in ("included", "excluded", "failed") or not row["stage"] or not row["reason"]):
            raise ValueError("Invalid tissue decision.")
    for row in estimates:
        if (not set(EST).issubset(row) or row["id.outcome"] != study or
                not all(math.isfinite(float(row[k])) for k in ("b", "se", "pval"))
                or float(row["se"]) <= 0 or not 0 <= float(row["pval"]) <= 1):
            raise ValueError("Invalid estimate.")
        if row["method"] == "Wald ratio" and (row["nsnp"] != "1" or not row["SNP"]
                or not math.isfinite(float(row["F_statistic"]))):
            raise ValueError("Missing Wald-ratio instrument or strength.")


def run_live(directory, signature, worker, pause=time.sleep):
    ids = outcome_list()
    state = directory / "mr11_checkpoint"
    state.mkdir(parents=True, exist_ok=True)
    # The OS releases this lock on process death, including on Windows.
    with closing(sqlite3.connect(str(state / "writer.sqlite"), timeout=0)) as lock:
        lock.execute("BEGIN IMMEDIATE")
        sig = state / "signature.json"
        if sig.exists() and sig.read_text(encoding="utf-8") != signature:
            raise ValueError("Input, code or package versions changed. Start in a fresh repository copy.")
        write_atomic(sig, signature.encode("utf-8"))
        audit = {study: [failed_pair(study, t, "acquisition", "not_attempted") for t in TISSUES]
                 for study in ids}
        estimates = {study: [] for study in ids}
        def publish(complete):
            suffix = "" if complete else ".partial"
            for stem, fields, rows in (
                    ("HAS2_Additional_Outcomes", EST, estimates),
                    ("HAS2_Additional_11_decisions", AUDIT, audit)):
                records = [row for study in ids for row in rows[study]]
                write_atomic(directory / (stem + suffix + ".csv"), csv_bytes(fields, records))
            write_atomic(state / "run_status.txt", ("complete\n" if complete else "partial\n").encode())
            if complete:
                for name in ("HAS2_Additional_Outcomes.partial.csv", "HAS2_Additional_11_decisions.partial.csv"):
                    path = directory / name
                    if path.exists():
                        path.unlink()
        write_atomic(state / "run_status.txt", b"in_progress\n")
        def load_results(study, folder):
            rows = read_rows(folder / "audit.csv")
            values = read_rows(folder / "estimates.csv") if (folder / "estimates.csv").exists() else []
            validate(study, rows, values)
            audit[study], estimates[study] = rows, values
        for study in ids:
            if (state / study / "complete").is_dir():
                load_results(study, state / study / "complete")
        prepared = state / "prepared.rds"
        if not prepared.exists():
            with tempfile.TemporaryDirectory(dir=state) as tmp:
                new = Path(tmp) / "prepared.rds"
                try:
                    worker("--prepare", new)
                except subprocess.CalledProcessError as exc:
                    reason = error_reason(exc)
                    for study in ids:
                        audit[study] = [failed_pair(study, t, "preparation", reason) for t in TISSUES]
                    publish(False)
                    print("Preparation failed. Check the GTEx input, F conflicts, dependencies, and credentials.")
                    return 2
                if not new.stat().st_size:
                    raise ValueError("Empty exposure checkpoint.")
                os.replace(new, prepared)

        retry = []
        def process(study):
            folder = state / study
            folder.mkdir(exist_ok=True)
            response = folder / "associations.rds"
            with tempfile.TemporaryDirectory(dir=folder) as tmp:
                stage = Path(tmp)
                if not response.exists():
                    try:
                        worker("--fetch", prepared, study, stage / "associations.rds")
                    except subprocess.CalledProcessError as exc:
                        reason = error_reason(exc)
                        audit[study] = [failed_pair(study, t, "acquisition", reason) for t in TISSUES]
                        return reason
                    if not (stage / "associations.rds").stat().st_size:
                        raise ValueError("Empty response checkpoint.")
                    os.replace(stage / "associations.rds", response)
                    pause(3)
                output = stage / "result"
                output.mkdir()
                try:
                    worker("--analyse", prepared, response, study, output)
                except subprocess.CalledProcessError:
                    audit[study] = [failed_pair(study, t, "analysis", "worker_error") for t in TISSUES]
                    return None
                load_results(study, output)
                if all(r["decision"] != "failed" for r in audit[study]):
                    output.rename(folder / "complete")
                else:
                    for f in output.iterdir():
                        os.replace(f, folder / ("last_attempt_" + f.name))
                return None

        quota = {"HTTP_401", "HTTP_403", "HTTP_429", "check_credentials"}
        for study in ids:
            if (state / study / "complete").is_dir():
                continue
            outcome = process(study)
            publish(False)
            if outcome in quota:
                break
            if outcome:
                retry.append(study)
        else:
            if retry:
                pause(6)
            for study in retry:
                outcome = process(study)
                publish(False)
                if outcome in quota:
                    break
        complete = all((state / study / "complete").is_dir() for study in ids)
        publish(complete)
        print("Complete: inspect the 22 decisions." if complete else
              "Partial: inspect the 22 partial decisions, then rerun the same command.")
        return 0 if complete else 2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--live", nargs=2, metavar=("RSCRIPT", "VERSIONS"))
    args = parser.parse_args()
    if not args.live:
        if archive_table() != (HERE / ARCHIVE_NAME).read_bytes().replace(b"\r\n", b"\n"):
            raise ValueError("Archived decision table differs from the manuscript export.")
        print("Verified 22 historical decisions against the submitted MR export.")
        return 0
    interpreter, versions = args.live
    directory = ROOT / "data"
    path = directory / "HAS2_eQTL_GTEx_Portal.csv"
    if not path.exists():
        path = directory / "HAS2_eQTL_GTEx Portal.csv"
    def worker(mode, *params):
        cmd = [interpreter, "--vanilla", str(RFILE), mode, *(str(p) for p in params)]
        try:
            subprocess.run(cmd, cwd=ROOT, stderr=subprocess.PIPE, text=True, errors="replace", check=True)
        except subprocess.CalledProcessError as exc:
            print(f"{mode} failed ({error_reason(exc)}).", file=sys.stderr)
            raise
    return run_live(directory, version_signature(path, versions), worker)

if __name__ == "__main__":
    raise SystemExit(main())
