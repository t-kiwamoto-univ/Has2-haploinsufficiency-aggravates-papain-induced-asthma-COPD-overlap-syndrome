"""Collect a new, resumable OpenGWAS screen. Start in an empty directory."""
import argparse
import csv
import hashlib
import json
import math
import os
import re
import sqlite3
import time
from collections import Counter
from contextlib import closing
from pathlib import Path
from urllib.request import Request, urlopen

from prepare import ALLELES, CHECKPOINT, DEFAULT_DIR, REQUIRED, PHASE, align, clean, number, write_csv

KEYWORDS = re.compile(
    "lung|respirat|pneumonia|asthma|copd|bronch|pulmonary|infect|sepsis|covid|influenza|flu|"
    "tuberculosis|tb|ntm|mycobacteri|aspergill|cytomegalo|cmv|cryptococc|ards|acute lung injury|"
    "ali|respiratory failure|mesothelio|allergy|allergic|eczema|dermatitis|rheumatoid|arthritis|"
    "autoimmune|lupus|psoriasis|cancer|carcinoma|melanoma|tumor|malignan|squamous|adenocarc|"
    "neoplasm|cardio|cardiovascular|heart|myocardial|coronary|stroke|infarction|ischemia|atrial|"
    "ventricular|cerebral|osteoporosis|fracture|bone", re.I)
BASE = "https://api.opengwas.io/api/"
# This manifest records the fixed batch assignments as well as dataset IDs.
MANIFEST = "selected_datasets.csv"
ARCHIVED_SHA256 = "d703b99ab6910676d219c966ab78262d2939ae141e5afa3653eb525b2b612ed1"
BATCH_SIZE = 10
BASE_FIELDS = ["id", "rsid", "trait", "ea", "nea", "beta", "p"]


def query(endpoint, token, payload=None):
    body = None if payload is None else json.dumps(payload).encode()
    request = Request(BASE + endpoint, data=body, headers={
        "Authorization": "Bearer " + token, "Content-Type": "application/json",
        "Accept": "application/json", "User-Agent": "HAS2-Figure7/1"})
    with urlopen(request, timeout=600) as reply:
        if reply.status != 200:
            raise ValueError(f"Unexpected HTTP status {reply.status}")
        return json.load(reply)


def select(metadata):
    studies = list(metadata.values()) if isinstance(metadata, dict) else metadata
    if not isinstance(studies, list) or not studies:
        raise ValueError("Empty or malformed GWAS metadata")
    if any(not isinstance(r, dict) or not r.get("id") or "trait" not in r for r in studies):
        raise ValueError("Unexpected GWAS metadata record")
    matching = []
    for r in studies:
        n = number(r.get("sample_size"))
        if math.isfinite(n) and n >= 10000 and KEYWORDS.search(str(r["trait"] or "")):
            matching.append((n, r["id"]))
    ids = [dataset for _, dataset in sorted(matching, key=lambda r: -r[0])]
    if not ids or len(ids) != len(set(ids)):
        raise ValueError("No matching study IDs, or duplicated study IDs")
    return [dict(batch=i // BATCH_SIZE + 1, id=dataset) for i, dataset in enumerate(ids)]


def validate(rows, ids):
    if not isinstance(rows, list):
        raise ValueError("Expected an association array; retry this batch")
    keys = set()
    for row in rows:
        if not isinstance(row, dict) or not REQUIRED.issubset(row):
            raise ValueError("Incomplete OpenGWAS association record")
        key = (row["id"], row["rsid"])
        if key in keys or key[0] not in ids or key[1] not in ALLELES:
            raise ValueError(f"Unexpected or duplicate association: {key}")
        keys.add(key)


def confirm_unflagged(rows, request):
    # Some direct responses omit proxy fields. Confirm the association using a
    # second, direct-only query before giving it an explicit direct status.
    unknown = [r for r in rows if not clean(r.get("proxy"))]
    if not unknown:
        return
    ids = list(dict.fromkeys(r["id"] for r in unknown))
    direct = request("associations", {"variant": list(ALLELES), "id": ids, "proxies": 0})
    validate(direct, ids)
    lookup = {(r["id"], r["rsid"]): r for r in direct}
    for row in unknown:
        key = row["id"], row["rsid"]
        match = lookup.get(key)
        if (not match or clean(row.get("proxy_snp")) not in ("", row["rsid"])
                or any(clean(row.get(k)) for k in PHASE)
                or any(clean(row[k]).upper() != clean(match[k]).upper() for k in ("ea", "nea"))
                or any(number(row[k]) != number(match[k]) for k in ("beta", "p"))):
            raise ValueError(f"Unflagged association could not be confirmed as direct: {key}")
        row["proxy"] = False


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        if not reader.fieldnames:
            raise ValueError(f"Missing CSV header in {path}")
        return reader.fieldnames, list(reader)


def fields_for(rows):
    return list(dict.fromkeys([*BASE_FIELDS, *(k for r in rows for k in r)]))


def collect(directory, request=query, pause=time.sleep):
    directory.mkdir(parents=True, exist_ok=True)
    output = directory / CHECKPOINT
    state = directory / "figure7_batches"
    manifest = state / MANIFEST
    if output.is_file() and not manifest.exists():
        if hashlib.sha256(output.read_bytes()).hexdigest() == ARCHIVED_SHA256:
            print("Verified the archived checkpoint. Proceed to Fig7_2 or Fig7_3.")
            return
        raise ValueError("Existing checkpoint. Use a separate empty directory for a new screen.")
    # SQLite's OS-managed exclusive writer reservation is released on process death.
    with closing(sqlite3.connect(directory / "figure7_writer.sqlite", timeout=0)) as lock:
        lock.execute("BEGIN IMMEDIATE")
        if not manifest.exists() and (output.exists() or (directory / "GWAS_Done_IDs.txt").exists()):
            raise ValueError("Existing archived/legacy run. Use a new directory for live extraction.")
        state.mkdir(exist_ok=True)
        token = os.environ.get("OPENGWAS_JWT", "").strip()
        def authenticated(endpoint, payload=None):
            if not token or token == "[YOUR_API_TOKEN_HERE]":
                raise ValueError("Set OPENGWAS_JWT in your local environment for live requests")
            return request(endpoint, token, payload)
        if not manifest.exists():
            if any(state.glob("batch_*.csv")):
                raise ValueError("Batch files exist without their selection manifest")
            write_csv(manifest, ["batch", "id"], select(authenticated("gwasinfo")))
        _, selection = read_csv(manifest)
        ids = [r["id"] for r in selection]
        if not all(ids) or not ids or len(set(ids)) != len(ids):
            raise ValueError("Invalid selection manifest")
        batches = {}
        for row in selection:
            batch = int(row["batch"])
            if batch < 1:
                raise ValueError("Invalid batch number")
            batches.setdefault(batch, []).append(row["id"])
        combined, status, mappings = [], [], {}
        for batch, requested in batches.items():
            receipt = state / f"batch_{batch:05d}.csv"
            if not receipt.exists():
                rows = authenticated("associations", {
                    "variant": list(ALLELES), "id": requested, "proxies": 1, "r2": 0.8,
                    "align_alleles": 1, "palindromes": 1, "maf_threshold": 0.3})
                validate(rows, requested)
                confirm_unflagged(rows, authenticated)
                for row in rows:
                    align(row, mappings)
                # Even an empty successful response gets a complete CSV with a header.
                # The atomic file replacement itself is the only completion marker.
                write_csv(receipt, fields_for(rows), rows)
                pause(2)
            fields, saved = read_csv(receipt)
            if not REQUIRED.issubset(fields):
                raise ValueError(f"Missing columns in {receipt}")
            validate(saved, requested)
            for row in saved:
                align(row, mappings)
            counts = Counter(r["id"] for r in saved)
            status.extend(dict(id=i, returned=counts[i], status="returned" if counts[i]
                               else "no_hit") for i in requested)
            combined.extend(saved)
        write_csv(output, fields_for(combined), combined)
        write_csv(directory / "figure7_acquisition_status.csv", ["id", "returned", "status"], status)
        print(f"Saved {len(combined)} associations for {len(ids)} selected datasets.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", type=Path, default=DEFAULT_DIR)
    collect(parser.parse_args().directory)
