"""Recompute 22 derived CSV files in a temporary folder and compare all cells."""
import csv
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
JOBS = [
    ("benchmark", ["reanalyse.py", "audit.py", "decision.py"],
     ["counts.csv", "group_sizes.csv", "library_by_seed.csv", "library_totals.csv",
      "workload.csv", "timing_windows.csv"], 15),
    ("long_runs", ["tables.py"], ["out.json", "equal.json"], 7),
]


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as source:
        return list(csv.reader(source))


def compare(path, saved):
    rows, ref = read(path), read(saved)
    if len(rows) != len(ref):
        raise ValueError(f"{saved.name} has a different row count")
    for i, (actual, expected) in enumerate(zip(rows, ref, strict=True), 1):
        for j, (a, b) in enumerate(zip(actual, expected, strict=True), 1):
            if a == b:
                continue
            try:
                if math.isclose(float(a), float(b), abs_tol=1e-10, rel_tol=1e-10):
                    continue
            except ValueError:
                pass
            raise ValueError(f"{saved.name}, row {i}, column {j}: {a!r} differs from {b!r}")


def main():
    if not __debug__:
        raise RuntimeError("Run without -O or -OO to enable the analysis checks.")
    with tempfile.TemporaryDirectory(prefix="emdagent_") as scratch:
        for folder, scripts, sources, expected in JOBS:
            work = Path(scratch) / folder
            work.mkdir()
            for filename in scripts + sources:
                shutil.copyfile(ROOT / folder / filename, work / filename)
            for script in scripts:
                subprocess.run([sys.executable, "-B", script], cwd=work, check=True)
            files = sorted(p for p in work.glob("*.csv") if p.name not in sources)
            if len(files) != expected:
                raise ValueError(f"Expected {expected} derived CSVs for {folder}, found {len(files)}")
            for output in files:
                compare(output, ROOT / folder / output.name)
            print(f"{folder} — all {len(files)} reconstructed tables match.", flush=True)


if __name__ == "__main__":
    main()
