#!/usr/bin/env python3
"""Parse skani dist output and attach NCBI/local reference metadata.

skani can skip an unreadable reference and still exit 0. A clean exit code is
therefore not evidence that every intended genome was compared. This parser
reconciles the intended reference set against the accessions that actually
appear in the skani table, using the skani log to distinguish a silent skip
from a pair omitted only because aligned fraction was below --min-af.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from speciesid_lib import dump_json  # noqa: E402


SKIP_RE = re.compile(r"WARN\s+(\S+)\s+is not a valid fasta/fastq file; skipping", re.I)
SKIP_SHORT_RE = re.compile(r"WARN\s+File\s+(\S+)\s+consists of only contigs", re.I)


def skipped_files(log_text: str) -> set[str]:
    skipped = set()
    for line in log_text.splitlines():
        for regex in (SKIP_RE, SKIP_SHORT_RE):
            match = regex.search(line)
            if match:
                skipped.add(Path(match.group(1)).name)
    return skipped


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--skani-tsv", required=True)
    p.add_argument("--refs-json", required=True)
    p.add_argument("--skani-log", default="")
    p.add_argument("--out-json", required=True)
    args = p.parse_args()

    refs = json.loads(Path(args.refs_json).read_text())
    by_name = {}
    for gm in refs.get("genomes", []):
        path = Path(gm.get("fasta_path", ""))
        by_name[path.name] = gm
        by_name[str(path)] = gm
        by_name[gm["accession"]] = gm

    hits = []
    observed_files: set[str] = set()
    skani_path = Path(args.skani_tsv)
    if skani_path.exists() and skani_path.stat().st_size > 0:
        with skani_path.open("r", encoding="utf-8") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                ref_file = row.get("Ref_file", "")
                observed_files.add(Path(ref_file).name)
                gm = by_name.get(ref_file) or by_name.get(Path(ref_file).name) or {}
                ani = float(row["ANI"])
                af_ref = float(row["Align_fraction_ref"])
                af_qry = float(row["Align_fraction_query"])
                hits.append({
                    "accession": gm.get("accession", Path(ref_file).name.replace(".fna.gz", "").replace(".fna", "")),
                    "species": gm.get("species", "Unknown"),
                    "genus": gm.get("genus", ""),
                    "organism_name": gm.get("organism_name", ""),
                    "is_type_strain": gm.get("is_type_strain", False),
                    "type_display": gm.get("type_display", ""),
                    "refseq_category": gm.get("refseq_category", ""),
                    "assembly_level": gm.get("assembly_level", ""),
                    "ani_pct": round(ani, 2),
                    "align_fraction_ref_pct": round(af_ref, 2),
                    "align_fraction_query_pct": round(af_qry, 2),
                    "max_align_fraction_pct": round(max(af_ref, af_qry), 2),
                })
    hits.sort(key=lambda h: (h["ani_pct"], h["max_align_fraction_pct"]), reverse=True)

    log_text = ""
    if args.skani_log and Path(args.skani_log).exists():
        log_text = Path(args.skani_log).read_text(encoding="utf-8", errors="replace")
    skipped = skipped_files(log_text)

    compared_accessions = []
    comparison_failures = []
    below_report_threshold = []
    for gm in refs.get("genomes", []):
        acc = gm.get("accession") or ""
        fasta_name = Path(gm.get("fasta_path", "")).name
        if not acc or not fasta_name or fasta_name == "EMPTY.fna.gz":
            comparison_failures.append(acc or fasta_name or "unknown")
            continue
        if fasta_name in observed_files or acc in {h["accession"] for h in hits}:
            compared_accessions.append(acc)
            continue
        if fasta_name in skipped or any(fasta_name in item or acc in item for item in skipped):
            comparison_failures.append(acc)
            continue
        # Valid genome omitted only because aligned fraction was below --min-af.
        # That is a completed comparison with no reportable hit, not a skip.
        compared_accessions.append(acc)
        below_report_threshold.append(acc)

    result = {
        "tool": "skani",
        "queried_species": refs.get("queried_species", []),
        "excluded_species": refs.get("excluded_species", []),
        "reference_genomes_tested": len(refs.get("genomes", [])),
        "genomes_selected": refs.get("genomes_selected", len(refs.get("genomes", []))),
        "download_failures": refs.get("download_failures", []),
        "query_failures": refs.get("query_failures", []),
        "comparison_failures": comparison_failures,
        "comparisons_succeeded": len(compared_accessions),
        "compared_accessions": sorted(compared_accessions),
        "below_report_threshold": below_report_threshold,
        "skani_skipped_files": sorted(skipped),
        "outcomes": refs.get("outcomes", []),
        "hits": hits,
        "best_hit": hits[0] if hits else None,
    }
    dump_json(Path(args.out_json), result)
    if comparison_failures:
        print("WARNING: skani did not compare: " + ", ".join(comparison_failures), file=sys.stderr)
    if result["best_hit"]:
        bh = result["best_hit"]
        print(f"Top ANI hit: {bh['species']} {bh['ani_pct']}%")
    else:
        print("No skani hits.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
