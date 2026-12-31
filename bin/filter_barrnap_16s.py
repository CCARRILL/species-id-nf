#!/usr/bin/env python3
"""Filter barrnap FASTA/GFF output down to 16S rRNA sequences."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from speciesid_lib import dump_json, filter_barrnap_16s  # noqa: E402


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--gff", required=True)
    p.add_argument("--raw-fna", required=True)
    p.add_argument("--out-fna", required=True)
    p.add_argument("--out-json", required=True)
    p.add_argument("--min-len", type=int, default=800)
    args = p.parse_args()

    gff_text = Path(args.gff).read_text(encoding="utf-8", errors="replace") if Path(args.gff).exists() else ""
    raw = Path(args.raw_fna)
    seqs = filter_barrnap_16s(gff_text, raw, Path(args.out_fna), args.min_len)
    dump_json(Path(args.out_json), {"recovered_sequences": seqs})
    print(f"Recovered {len(seqs)} 16S sequence(s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
