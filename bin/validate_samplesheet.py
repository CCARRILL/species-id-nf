#!/usr/bin/env python3
"""Validate a species-id samplesheet and emit a normalised CSV.

Required columns: sample, fastq_1, fastq_2, assembly
Each row must provide paired FASTQ reads and/or an assembly FASTA.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path


REQUIRED = ["sample", "fastq_1", "fastq_2", "assembly"]
FASTQ_SUFFIXES = (".fastq", ".fq", ".fastq.gz", ".fq.gz")
FASTA_SUFFIXES = (".fa", ".fna", ".fasta", ".fa.gz", ".fna.gz", ".fasta.gz")


def fail(msg: str) -> None:
    print(f"ERROR: {msg}", file=sys.stderr)
    sys.exit(2)


def resolve_existing(path_str: str, base: Path) -> Path:
    return resolve_existing_multi(path_str, [base, Path.cwd()])


def resolve_existing_multi(path_str: str, bases: list[Path]) -> Path:
    p = Path(path_str)
    candidates = [p] if p.is_absolute() else [b / p for b in bases] + [p]
    for cand in candidates:
        if cand.exists():
            return cand.resolve()
    return candidates[0].resolve()


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--samplesheet", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--base-dir", action="append", default=[])
    args = parser.parse_args()

    sheet = Path(args.samplesheet)
    if not sheet.exists():
        fail(f"Samplesheet not found: {sheet}")

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    search_bases = [sheet.parent, Path.cwd()] + [Path(p) for p in args.base_dir]

    with sheet.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        if not reader.fieldnames:
            fail("Samplesheet is empty or missing a header row.")
        fields = [f.strip() for f in reader.fieldnames]
        missing = [c for c in REQUIRED if c not in fields]
        if missing:
            fail(f"Samplesheet missing required columns: {', '.join(missing)}")

        rows = []
        seen = set()
        for i, raw in enumerate(reader, start=2):
            sample = (raw.get("sample") or "").strip()
            fq1 = (raw.get("fastq_1") or "").strip()
            fq2 = (raw.get("fastq_2") or "").strip()
            asm = (raw.get("assembly") or "").strip()
            if not sample:
                fail(f"Row {i}: sample name is empty.")
            if sample in seen:
                fail(f"Row {i}: duplicate sample name '{sample}'.")
            seen.add(sample)
            if bool(fq1) != bool(fq2):
                fail(f"Row {i} ({sample}): provide both fastq_1 and fastq_2, or neither.")
            if not fq1 and not asm:
                fail(f"Row {i} ({sample}): provide paired FASTQ reads and/or an assembly.")
            rec = {"sample": sample, "fastq_1": "", "fastq_2": "", "assembly": ""}
            if fq1:
                p1 = resolve_existing_multi(fq1, search_bases)
                p2 = resolve_existing_multi(fq2, search_bases)
                if not p1.exists():
                    fail(f"Row {i} ({sample}): fastq_1 not found: {fq1}")
                if not p2.exists():
                    fail(f"Row {i} ({sample}): fastq_2 not found: {fq2}")
                if not str(p1).endswith(FASTQ_SUFFIXES) or not str(p2).endswith(FASTQ_SUFFIXES):
                    fail(f"Row {i} ({sample}): FASTQ files must end with {FASTQ_SUFFIXES}")
                rec["fastq_1"] = str(p1)
                rec["fastq_2"] = str(p2)
            if asm:
                pa = resolve_existing_multi(asm, search_bases)
                if not pa.exists():
                    fail(f"Row {i} ({sample}): assembly not found: {asm}")
                if not str(pa).endswith(FASTA_SUFFIXES):
                    fail(f"Row {i} ({sample}): assembly must end with {FASTA_SUFFIXES}")
                rec["assembly"] = str(pa)
            rows.append(rec)

    if not rows:
        fail("Samplesheet contains no data rows.")

    out_csv = outdir / "samplesheet.validated.csv"
    with out_csv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=REQUIRED)
        writer.writeheader()
        writer.writerows(rows)
    print(f"Validated {len(rows)} sample(s) -> {out_csv}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
