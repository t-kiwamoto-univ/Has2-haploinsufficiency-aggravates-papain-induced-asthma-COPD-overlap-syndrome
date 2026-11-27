"""Save 23 per-study R responses and resume incomplete OpenGWAS acquisition."""
import csv
import hashlib
import json
import os
import re
import sqlite3
import subprocess
import sys
import tempfile
import time
from contextlib import closing
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FIELDS = ("id", "status", "attempts", "returned_rows", "detail")
FINAL = "HAS2_All_Outcomes_with_F_stat.csv"
PARTIAL = "HAS2_All_Outcomes_with_F_stat.partial.csv"
STATUS = "mr23_acquisition_status.csv"


def save_status(directory, ledger):
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", newline="",
                                     dir=directory, delete=False) as handle:
        tmp = Path(handle.name)
        try:
            writer = csv.DictWriter(handle, fieldnames=FIELDS)
            writer.writeheader()
            writer.writerows(ledger.values())
            handle.flush()
            os.fsync(handle.fileno())
        except BaseException:
            handle.close()
            tmp.unlink()
            raise
    try:
        os.replace(tmp, directory / STATUS)
    finally:
        if tmp.exists():
            tmp.unlink()


def receipt(folder, study):
    count = int((folder / "count.txt").read_text().strip())
    payload = folder / "outcome.rds"
    if count < 0 or (count > 0) != payload.is_file() or (count and not payload.stat().st_size):
        raise ValueError(f"Incomplete outcome receipt: {folder.name}")
    with (folder / "target_status.csv").open(encoding="utf-8-sig", newline="") as stream:
        targets = list(csv.DictReader(stream))
    if (not targets or len({r["SNP"] for r in targets}) != len(targets)
            or any(r["id"] != study or not r["SNP"] or r["status"] not in
                   ("returned", "absent_after_direct_and_proxy_queries") for r in targets)
            or sum(r["status"] == "returned" for r in targets) != count):
        raise ValueError(f"Inconsistent target status: {folder.name}")
    return count


def error_reason(output):
    # Never copy tokens or response bodies into the public-facing status file.
    for code in ("401", "403", "429", "500", "502", "503", "504"):
        if re.search(r"(?<!\d)" + code + r"(?!\d)", output):
            return "HTTP " + code
    if "allowance" in output.lower():
        return "HTTP 429"
    if "set opengwas_jwt" in output.lower():
        return "Missing OPENGWAS_JWT"
    if "availability could not be confirmed" in output:
        return "Study availability could not be confirmed"
    if "Follow-up association returned" in output:
        return "Conflicting follow-up association"
    return "R outcome request failed"


def run(directory, signature, worker, pause=time.sleep):
    directory.mkdir(parents=True, exist_ok=True)
    state = directory / "mr23_checkpoint"
    state.mkdir(exist_ok=True)
    with closing(sqlite3.connect(str(state / "writer.sqlite"), timeout=0)) as lock:
        lock.execute("BEGIN IMMEDIATE")
        prepared = state / "prepared"
        if not prepared.exists():
            with tempfile.TemporaryDirectory(dir=state) as tmp:
                stage = Path(tmp) / "new"
                stage.mkdir()
                worker("--prepare", stage)
                if not (stage / "prepared.rds").stat().st_size:
                    raise ValueError("Empty clumped exposure checkpoint")
                (stage / "signature.json").write_text(json.dumps(signature), encoding="utf-8")
                stage.rename(prepared)
        if json.loads((prepared / "signature.json").read_text(encoding="utf-8")) != signature:
            raise ValueError("Input, code or software version changed. See TableS7_MR.md for a fresh run.")
        ids = (prepared / "ids.txt").read_text().splitlines()
        if len(ids) != 23 or len(set(ids)) != 23 or not all(re.fullmatch(r"[a-zA-Z0-9_-]+", i) for i in ids):
            raise ValueError("Expected 23 distinct GWAS IDs.")
        inputs = prepared / "prepared.rds"
        ledger = {i: dict(id=i, status="pending", attempts=0, returned_rows="", detail="") for i in ids}
        if (directory / STATUS).exists():
            with (directory / STATUS).open(encoding="utf-8", newline="") as handle:
                saved = list(csv.DictReader(handle))
            if [row["id"] for row in saved] != ids:
                raise ValueError("Status file does not match the GWAS list.")
            for row in saved:
                info = ledger[row["id"]]
                info["attempts"] = int(row["attempts"])
                if row["status"] == "failed":
                    info.update(status="failed", detail=row["detail"])
        # The atomic receipt, not a status string, proves acquisition completed.
        for study in ids:
            target = state / study
            if target.exists():
                n = receipt(target, study)
                ledger[study].update(status="success" if n else "no_data", returned_rows=n, detail="")
        save_status(directory, ledger)

        for pass_num in range(2):
            todo = [i for i in ids if ledger[i]["status"] in ("pending", "failed")]
            if not todo:
                break
            if pass_num:
                pause(6)
            defer = False
            for study in todo:
                info = ledger[study]
                info["attempts"] += 1
                with tempfile.TemporaryDirectory(dir=state) as tmp:
                    stage = Path(tmp) / "response"
                    stage.mkdir()
                    try:
                        worker("--fetch", inputs, study, stage)
                    except subprocess.CalledProcessError as error:
                        detail = error_reason(error.stderr or "")
                        info.update(status="failed", detail=detail, returned_rows="")
                        defer = detail in ("HTTP 401", "HTTP 403", "HTTP 429", "Missing OPENGWAS_JWT")
                    else:
                        n = receipt(stage, study)
                        stage.rename(state / study)
                        info.update(status="success" if n else "no_data", returned_rows=n, detail="")
                save_status(directory, ledger)
                print(study, info["status"], info["detail"], flush=True)
                if defer:
                    break
                pause(3)
            if defer:
                break

        incomplete = [i for i in ids if ledger[i]["status"] in ("failed", "pending")]
        with tempfile.TemporaryDirectory(dir=directory) as tmp:
            tmp = Path(tmp)
            paths = [str((state / i / "outcome.rds").resolve()) for i in ids
                     if ledger[i]["status"] == "success"]
            manifest = tmp / "paths.txt"
            manifest.write_text("".join(p + "\n" for p in paths), encoding="utf-8")
            new = tmp / "estimates.csv"
            worker("--estimate", inputs, manifest, new)
            with new.open(encoding="utf-8-sig", newline="") as handle:
                table = csv.DictReader(handle)
                if not {"id.outcome", "exposure", "b", "se", "pval"}.issubset(table.fieldnames or []):
                    raise ValueError("Invalid MR estimate export")
                if any(row["id.outcome"] not in ledger or ledger[row["id.outcome"]]["status"] != "success"
                       for row in table):
                    raise ValueError("Estimate from an unconfirmed study")
            output = directory / (PARTIAL if incomplete else FINAL)
            os.replace(new, output)
        if incomplete:
            print(f"PARTIAL: {len(incomplete)} unresolved ID(s). See {STATUS}; rerun the same command.")
            return 2
        if (directory / PARTIAL).exists():
            (directory / PARTIAL).unlink()
        print(f"Complete: all {len(ids)} IDs resolved. Results: {output}")
        return 0


def main():
    rscript, versions = sys.argv[1:]
    rfile = ROOT / "TableS7_MR.r"
    directory = ROOT / "data"
    inputs = [directory / "HAS2_eQTL_GTEx_Portal.csv", rfile, ROOT / "mr_association_probe.R", Path(__file__)]
    signature = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}
    signature["package_versions"] = versions

    def worker(*args):
        # Inherit the calling R environment, including user libraries and the JWT.
        cmd = [rscript, str(rfile)] + [str(a) for a in args]
        if args[0] == "--fetch":
            subprocess.run(cmd, cwd=ROOT, stderr=subprocess.PIPE, stdout=subprocess.DEVNULL,
                           text=True, errors="replace", check=True)
        else:
            subprocess.run(cmd, cwd=ROOT, check=True)
    return run(directory, signature, worker)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, sqlite3.Error, ValueError, subprocess.CalledProcessError) as exc:
        sys.exit(str(exc))
