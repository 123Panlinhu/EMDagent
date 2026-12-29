"""Check a local copy of the companion data without executing any archived code."""
from collections import Counter
import argparse
import csv
import hashlib
from itertools import product
from pathlib import Path

COMMIT = "4a44106b3e513c86cfe129480a0d8597ea660130"
MANIFEST = "0913aa60a6db72ddc361b183232960cf897ebafff54fede7a119c48b17a61f02"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def rows(root, path):
    with (root / path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def verify(root):
    index = (root / "MANIFEST.sha256").read_bytes()
    check(hashlib.sha256(index).hexdigest() == MANIFEST, "use the source archive at " + COMMIT)
    entries = index.decode().splitlines()
    for entry in entries:
        digest, rel = entry.split("  ", 1)
        with (root / rel).open("rb") as f:
            check(hashlib.file_digest(f, "sha256").hexdigest() == digest, "digest mismatch for " + rel)
    runs = rows(root, "benchmark/counts.csv")
    policies = set(r["arm"] for r in runs)
    ids = [(r["task"], int(r["seed_index"]), r["arm"]) for r in runs]
    check(len(policies) == 12 and len(runs) == 960 and
          set(ids) == set(product(("H", "T"), range(40), policies)), "unmatched run grid")
    check(all(int(r["requests"]) == 4096 for r in runs), "inconsistent run budget")
    full = {(r["task"], int(r["seed_index"])): int(r["qualified"]) for r in runs if r["arm"] == "full"}
    molecules = rows(root, "benchmark/fig2a_qualified_records.csv")
    observed = Counter((r["task"], int(r["seed_index"])) for r in molecules)
    check(len(full) == 80 and observed == Counter(full) and len(molecules) == 2998, "Fig. 2a mismatch")
    decisions = rows(root, "benchmark/decision_rounds.csv")
    keys = {(r["task"], int(r["seed_index"]), r["arm"], int(r["round"])) for r in decisions}
    expected = set(product(("H", "T"), range(40), policies - {"htvs"}, (2, 3, 4)))
    check(len(decisions) == 2640 and keys == expected, "decision coverage mismatch")
    check(all(int(r["parents"]) == 24 and int(r["requests"]) == 1024 for r in decisions),
          "decision contract mismatch")
    extended = rows(root, "qualified_candidates.csv")
    check(len(extended) == 4246 and sum(int(r["retained"]) for r in extended) == 2914,
          "extended search mismatch")
    print(f"Verified {len(entries)} files at {COMMIT[:7]}.")
    print("960 matched runs | 2,640 decision summaries | 2,998 benchmark records (full arm)")
    print("4,246 extended-search records | 2,914 retained representatives")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="extracted source-data directory containing MANIFEST.sha256")
    verify(parser.parse_args().archive)
