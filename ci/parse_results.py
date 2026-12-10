"""Summarize collected ArgonMD benchmark logs into one CSV.

Usage: python3 ci/parse_results.py <collected-data-dir> <output.csv>

Log file names encode the matrix values as
BENCH__MODULE__tTHREADS__cCHUNKS__nNODES__aATOMS__sSTEPS__LAUNCHER__JULIA_TAG.log
"""

import csv
import re
import sys
from pathlib import Path

WALLTIME_RE = re.compile(r"walltime for (\d+) MD steps:\s+([0-9.]+) sec")
JULIA_VERSION_RE = re.compile(r"Julia Version (\S+)")

FIELDS = [
    "bench",
    "module",
    "threads",
    "chunks",
    "nodes",
    "atoms",
    "steps",
    "launcher",
    "julia_tag",
    "julia_version",
    "walltime_sec",
    "log",
]


def parse_log(log):
    parts = log.stem.split("__")
    if len(parts) != 9:
        return None
    bench, module, threads, chunks, nodes, atoms, steps, launcher, julia_tag = parts
    text = log.read_text(errors="replace")
    walltime = WALLTIME_RE.search(text)
    version = JULIA_VERSION_RE.search(text)
    return {
        "bench": bench,
        "module": module,
        "threads": threads.removeprefix("t"),
        "chunks": chunks.removeprefix("c"),
        "nodes": nodes.removeprefix("n"),
        "atoms": atoms.removeprefix("a"),
        "steps": steps.removeprefix("s"),
        "launcher": launcher,
        "julia_tag": julia_tag,
        "julia_version": version.group(1) if version else "",
        "walltime_sec": walltime.group(2) if walltime else "",
        "log": str(log),
    }


def main():
    data_dir = Path(sys.argv[1])
    out_csv = sys.argv[2]
    rows = [row for log in sorted(data_dir.rglob("*.log")) if (row := parse_log(log))]
    with open(out_csv, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {len(rows)} rows to {out_csv}")


if __name__ == "__main__":
    main()
