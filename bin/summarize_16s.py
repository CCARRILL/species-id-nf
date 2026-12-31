#!/usr/bin/env python3
"""Combine read-derived and assembly-derived 16S BLAST hits into one evidence JSON."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from speciesid_lib import candidate_species_from_16s, dump_json, parse_blast_16s  # noqa: E402


def section(blast_path: str, seq_json: str, method: str, recruited: int | None, exclude: set[str]) -> dict:
    hits = parse_blast_16s(Path(blast_path), exclude) if blast_path else []
    seqs = []
    if seq_json and Path(seq_json).exists():
        import json
        seqs = json.loads(Path(seq_json).read_text()).get("recovered_sequences", [])
    available = bool(blast_path) or bool(seq_json)
    return {
        "available": available,
        "method": method,
        "recruited_read_alignments": recruited,
        "recovered_sequences": seqs,
        "top_hits": hits[:15],
        "best_hit": hits[0] if hits else None,
    }


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--reads-blast", default="")
    p.add_argument("--reads-seqs", default="")
    p.add_argument("--reads-method", default="not_run_no_raw_reads")
    p.add_argument("--recruited", type=int, default=-1)
    p.add_argument("--asm-blast", default="")
    p.add_argument("--asm-seqs", default="")
    p.add_argument("--max-candidates", type=int, default=2)
    p.add_argument("--exclude-species", action="append", default=[])
    p.add_argument("--out-json", required=True)
    args = p.parse_args()

    exclude = {s.strip() for s in args.exclude_species if s and s.strip()}
    reads_available = bool(args.reads_blast or args.reads_seqs or args.recruited >= 0)
    reads_section = section(
        args.reads_blast, args.reads_seqs, args.reads_method,
        args.recruited if args.recruited >= 0 else None, exclude,
    )
    reads_section["available"] = reads_available
    asm_section = section(args.asm_blast, args.asm_seqs, "barrnap_on_assembly -> blastn", None, exclude)

    primary_source = "reads" if reads_section.get("best_hit") else ("assembly" if asm_section.get("best_hit") else "none")
    primary_hits = reads_section.get("top_hits", []) if primary_source == "reads" else asm_section.get("top_hits", [])
    primary_best = primary_hits[0] if primary_hits else None

    agree = None
    if reads_section.get("best_hit") and asm_section.get("best_hit"):
        agree = reads_section["best_hit"]["genus"].lower() == asm_section["best_hit"]["genus"].lower()

    result = {
        "primary_source": primary_source,
        "primary_best_hit": primary_best,
        "candidate_species": candidate_species_from_16s(primary_hits, args.max_candidates),
        "reads_vs_assembly_genus_agree": agree,
        "from_reads": reads_section,
        "from_assembly": asm_section,
    }
    dump_json(Path(args.out_json), result)
    if primary_best:
        print(f"Primary 16S ({primary_source}): {primary_best['species']} {primary_best['pident']}%")
    else:
        print("No 16S hits recovered.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
