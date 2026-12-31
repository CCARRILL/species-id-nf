#!/usr/bin/env python3
"""Parse mash dist output against an assembly report and emit candidate JSON."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from speciesid_lib import dump_json, load_assembly_report, parse_mash_hits  # noqa: E402


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--mash-tsv", required=True)
    p.add_argument("--assembly-report", required=True)
    p.add_argument("--max-candidates", type=int, default=6)
    p.add_argument("--exclude-species", action="append", default=[])
    p.add_argument("--out-json", required=True)
    args = p.parse_args()

    lookup = load_assembly_report(Path(args.assembly_report))
    exclude = {s.strip() for s in args.exclude_species if s and s.strip()}
    result = parse_mash_hits(Path(args.mash_tsv), lookup, args.max_candidates, exclude)
    dump_json(Path(args.out_json), result)
    best = result.get("best_hit")
    if best:
        print(f"Top Mash hit: {best['species']} {best['accession']} D={best['distance']}")
    else:
        print("No Mash hits within the configured distance.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
