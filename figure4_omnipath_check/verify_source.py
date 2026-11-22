"""Check a downloaded OmniPath source and reconstruct its measured candidate list."""
import argparse
import csv
import hashlib
import json
import lzma
from pathlib import Path


def sha256(path):
    with path.open("rb") as stream:
        digest = hashlib.sha256()
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def archive_pairs(path):
    with lzma.open(path, "rt", encoding="utf-8") as stream:
        reader = csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        csv.field_size_limit(128 * 1024 * 1024)
        for row in reader:
            if (row["ligrecextra"].lower() in ("true", "1")
                    and row["ncbi_tax_id_source"] == row["ncbi_tax_id_target"] == "9606"):
                yield row["source_genesymbol"], row["target_genesymbol"]


def verify(source_id, path):
    here = Path(__file__).resolve().parent
    records = json.loads((here / "sources.json").read_text(encoding="utf-8"))
    info = records["sources"][source_id]
    if sha256(path) != info["sha256"]:
        raise SystemExit("The downloaded bytes differ from the recorded snapshot.")
    if source_id == "api_20261122":
        interactions = json.loads(path.read_bytes())
        pairs = ((r["source_genesymbol"], r["target_genesymbol"]) for r in interactions)
    else:
        pairs = archive_pairs(path)
    symbols = set()
    n = 0
    for pair in pairs:
        if not all(isinstance(g, str) and g.strip() for g in pair):
            raise ValueError("Missing endpoint symbol")
        symbols.update(g.capitalize() for g in pair)
        n += 1
    with (here / "measured_features.tsv").open(encoding="utf-8") as stream:
        features = [r["gene"] for r in csv.DictReader(stream, delimiter="\t")]
    candidates = [g for g in features if g in symbols or g.capitalize() in symbols]
    with (here / info["measured_candidate_file"]).open(encoding="utf-8") as stream:
        expected = [r["gene"] for r in csv.DictReader(stream, delimiter="\t")]
    if n != info["source_rows"] or len(symbols) != info["unique_endpoint_symbols"] or candidates != expected:
        raise SystemExit("Reconstructed counts or measured gene identities differ.")
    print(f"MATCH: {n} interactions, {len(symbols)} endpoint symbols, {len(candidates)} measured candidates.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", choices=["api_20261122", "archive_20260624", "archive_20260625"])
    parser.add_argument("file", type=Path, help="Saved JSON response or compressed archive TSV")
    args = parser.parse_args()
    verify(args.source, args.file)
