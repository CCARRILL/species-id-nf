#!/usr/bin/env python3
"""Decompress an assembly if needed and write FASTA stats JSON."""

from __future__ import annotations

import argparse
import gzip
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from speciesid_lib import dump_json, fasta_stats  # noqa: E402


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--assembly", required=True)
    p.add_argument("--sample", required=True)
    p.add_argument("--source", default="user_provided")
    p.add_argument("--out-fasta", required=True)
    p.add_argument("--out-json", required=True)
    args = p.parse_args()

    src = Path(args.assembly)
    dest = Path(args.out_fasta)
    if str(src).endswith(".gz"):
        with gzip.open(src, "rb") as inf, dest.open("wb") as out:
            shutil.copyfileobj(inf, out)
    else:
        shutil.copyfile(src, dest)

    stats = fasta_stats(dest)
    if stats["contigs"] == 0 or stats["total_bp"] == 0:
        print(f"ERROR: assembly for {args.sample} is empty", file=sys.stderr)
        return 2
    dump_json(Path(args.out_json), {
        "sample": args.sample,
        "source": args.source,
        "original_path": str(src),
        "assembly_path": str(dest),
        "stats": stats,
    })
    return 0


if __name__ == "__main__":
    sys.exit(main())
