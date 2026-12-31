#!/usr/bin/env python3
"""Fail loudly if a required reference database is missing, empty, or truncated."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path


def fail(msg: str) -> None:
    print(f"ERROR: {msg}", file=sys.stderr)
    sys.exit(2)


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--mash-db", required=True)
    p.add_argument("--assembly-report", required=True)
    p.add_argument("--rrna16s-fasta", required=True)
    p.add_argument("--min-mash-bytes", type=int, default=1000)
    args = p.parse_args()

    mash = Path(args.mash_db)
    report = Path(args.assembly_report)
    rrna = Path(args.rrna16s_fasta)

    if not mash.exists():
        fail(f"Mash database not found: {mash}")
    if mash.stat().st_size < args.min_mash_bytes:
        fail(
            f"Mash database looks truncated or empty ({mash.stat().st_size} bytes): {mash}. "
            "A partial sketch must not be used; novelty calls would be unsafe."
        )

    if not report.exists():
        fail(f"Assembly report not found: {report}")
    rows = 0
    with report.open("r", encoding="utf-8", errors="replace") as fh:
        header = fh.readline()
        if not header.strip():
            fail(f"Assembly report is empty: {report}")
        for line in fh:
            if line.strip():
                rows += 1
    if rows < 1:
        fail(f"Assembly report has no data rows: {report}")

    if not rrna.exists():
        fail(f"16S FASTA not found: {rrna}")
    text = rrna.read_text(encoding="utf-8", errors="replace")
    if ">" not in text or len(text.strip()) < 50:
        fail(f"16S FASTA looks empty or truncated: {rrna}")

    print(f"Databases OK: mash={mash.stat().st_size} bytes, report_rows={rows}, 16S={rrna}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
