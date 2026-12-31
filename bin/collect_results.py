#!/usr/bin/env python3
"""Concatenate per-sample summary TSV files into one multi-sample table."""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--tsv", nargs="+", required=True)
    p.add_argument("--out", required=True)
    args = p.parse_args()

    rows = []
    fieldnames = None
    for path in args.tsv:
        with Path(path).open("r", encoding="utf-8") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            if fieldnames is None:
                fieldnames = reader.fieldnames
            rows.extend(list(reader))
    if not fieldnames:
        print("ERROR: no summary rows to collect", file=sys.stderr)
        return 2
    with Path(args.out).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {len(rows)} sample row(s) to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
