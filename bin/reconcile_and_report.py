#!/usr/bin/env python3
"""Reconcile Mash, 16S, ANI and optional rMLST evidence and write per-sample outputs."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from speciesid_lib import PIPELINE_VERSION, dump_json, reconcile_evidence  # noqa: E402
from tygs_advice import tygs_followup  # noqa: E402


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--sample", required=True)
    p.add_argument("--assembly-json", required=True)
    p.add_argument("--mash-json", required=True)
    p.add_argument("--rrna-json", required=True)
    p.add_argument("--ani-json", required=True)
    p.add_argument("--rmlst-json", default="")
    p.add_argument("--thresholds-json", required=True)
    p.add_argument("--reads-provided", action="store_true")
    p.add_argument("--outdir", required=True)
    args = p.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    assembly = json.loads(Path(args.assembly_json).read_text())
    mash = json.loads(Path(args.mash_json).read_text())
    rrna = json.loads(Path(args.rrna_json).read_text())
    ani = json.loads(Path(args.ani_json).read_text())
    thresholds = json.loads(Path(args.thresholds_json).read_text())
    rmlst = {"status": "not_run", "message": "rMLST stage was not run (optional; off by default)."}
    if args.rmlst_json and Path(args.rmlst_json).exists():
        rmlst = json.loads(Path(args.rmlst_json).read_text())

    rec = reconcile_evidence(mash, rrna, ani, thresholds, rmlst)
    tygs = tygs_followup(rec, mash, rrna, ani)
    rec["tygs_followup"] = tygs
    full = {
        "sample": args.sample,
        "pipeline_version": PIPELINE_VERSION,
        "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "assembly": assembly,
        "mash": mash,
        "rrna_16s": rrna,
        "ani": ani,
        "rmlst": rmlst,
        "reconciliation": rec,
        "inputs": {"reads_provided": bool(args.reads_provided)},
    }
    dump_json(outdir / f"{args.sample}_results.json", full)

    mash_b = mash.get("best_hit") or {}
    ani_b = ani.get("best_hit") or {}
    r16s_b = rrna.get("primary_best_hit") or {}
    asm_stats = assembly.get("stats") or {}
    tsv_row = {
        "sample": args.sample,
        "verdict": rec["verdict"],
        "confidence": rec["confidence"],
        "called_species": rec.get("called_species") or "",
        "ani_top_species": ani_b.get("species", ""),
        "ani_top_accession": ani_b.get("accession", ""),
        "ani_is_type_strain": ani_b.get("is_type_strain", ""),
        "ani_pct": ani_b.get("ani_pct", ""),
        "ani_align_fraction_ref_pct": ani_b.get("align_fraction_ref_pct", ""),
        "ani_align_fraction_query_pct": ani_b.get("align_fraction_query_pct", ""),
        "mash_top_species": mash_b.get("species", ""),
        "mash_top_accession": mash_b.get("accession", ""),
        "mash_distance": mash_b.get("distance", ""),
        "mash_shared_hashes": mash_b.get("shared_hashes", ""),
        "rrna16s_source": rrna.get("primary_source", ""),
        "rrna16s_top_species": r16s_b.get("species", ""),
        "rrna16s_top_accession": r16s_b.get("subject_accession", ""),
        "rrna16s_pident": r16s_b.get("pident", ""),
        "rrna16s_aln_len": r16s_b.get("alignment_length", ""),
        "rmlst_status": rmlst.get("status", ""),
        "rmlst_species": rmlst.get("species") or "",
        "rmlst_support_pct": rmlst.get("support_pct") if rmlst.get("support_pct") is not None else "",
        "assembly_source": assembly.get("source", ""),
        "assembly_bp": asm_stats.get("total_bp", ""),
        "assembly_contigs": asm_stats.get("contigs", ""),
        "disagreements_count": len(rec.get("disagreements", [])),
        "reference_download_failures": ",".join(rec.get("reference_download_failures") or []),
        "reference_query_failures": ",".join(rec.get("reference_query_failures") or []),
        "reference_comparison_failures": ",".join(rec.get("reference_comparison_failures") or []),
        "ani_comparisons_succeeded": rec.get("ani_comparisons_succeeded", ""),
        "incomplete_ani_evidence": rec.get("incomplete_ani_evidence", False),
        "rrna16s_recovered": bool(r16s_b),
        "tygs_followup": "yes" if tygs["recommended"] else "no",
        "tygs_reason": "; ".join(tygs["reasons"]),
    }
    tsv_path = outdir / f"{args.sample}_summary.tsv"
    with tsv_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(tsv_row.keys()), delimiter="\t")
        writer.writeheader()
        writer.writerow(tsv_row)

    th = rec["thresholds_used"]
    lines = [
        "=" * 78,
        f"BACTERIAL SPECIES IDENTIFICATION REPORT — {args.sample}",
        "=" * 78,
        f"Timestamp (UTC): {full['timestamp_utc']}",
        f"Pipeline:        species-id-nf v{PIPELINE_VERSION} (TYGS-inspired multi-evidence workflow)",
        f"VERDICT:         {rec['verdict'].upper()}  [confidence: {rec['confidence']}]",
        "",
        "INPUT SUMMARY",
        f"  Assembly:      {assembly.get('source')} ({asm_stats.get('contigs')} contigs, {asm_stats.get('total_bp', 0)/1e6:.2f} Mb, N50={asm_stats.get('n50_bp', 0):,} bp)",
        f"  Raw PE reads:  {'provided' if args.reads_provided else 'not provided'}",
        "",
        "THRESHOLDS APPLIED",
        f"  ANI species boundary:       >= {th['ani_species_pct']}% (borderline {th['ani_borderline_low_pct']}-{th['ani_species_pct']}%, min AF >= {th['ani_min_aligned_fraction_pct']}%)",
        "                              [Goris et al. 2007; Richter & Rossello-Mora 2009; Jain et al. 2018; Riesco & Trujillo 2024]",
        f"  Mash distance screen:       <= {th['mash_species_distance']} (borderline <= {th['mash_borderline_distance']})  [Ondov et al. 2016]",
        f"  16S rRNA corroboration:     >= {th['rrna16s_species_pct']}% species screen, >= {th['rrna16s_genus_pct']}% genus  [Kim et al. 2014; Yarza et al. 2014; Chun et al. 2018]",
        "",
        "1. MASH SCREEN (FRDR RefSeq Bacterial Mash DB v237 — Cooper, Carrillo & Koziol 2026)",
    ]
    if mash.get("species_summary"):
        for hit in mash["species_summary"][:5]:
            lines.append(
                f"  - {hit['species']:<35s} {hit['accession']}  D={hit['distance']:.5f}  hashes={hit['shared_hashes']}  ({hit['organism_name']})"
            )
    else:
        lines.append("  - No Mash hits within the configured screen distance.")

    lines += [
        "",
        f"2. WHOLE-GENOME ANI (skani vs {ani.get('reference_genomes_tested', 0)} NCBI type/reference genomes)",
    ]
    if ani.get("hits"):
        for hit in ani["hits"][:8]:
            tflag = "TYPE" if hit.get("is_type_strain") else (hit.get("refseq_category") or "ref")
            lines.append(
                f"  - {hit['species']:<35s} {hit['accession']}  ANI={hit['ani_pct']:6.2f}%  AF_ref={hit['align_fraction_ref_pct']:5.1f}%  AF_qry={hit['align_fraction_query_pct']:5.1f}%  [{tflag}]"
            )
    else:
        lines.append("  - No skani hits above 15% aligned fraction.")
    download_failures = ani.get("download_failures") or []
    query_failures = ani.get("query_failures") or []
    comparison_failures = ani.get("comparison_failures") or []
    if download_failures or query_failures or comparison_failures:
        lines.append("  REFERENCE RETRIEVAL FAILURES (incomplete ANI evidence; novelty calls are blocked):")
        for acc in download_failures:
            lines.append(f"    ! download failed: {acc}")
        for item in query_failures:
            lines.append(f"    ! NCBI query failed: {item}")
        for acc in comparison_failures:
            lines.append(f"    ! ANI comparison failed: {acc}")
    else:
        lines.append(
            f"  Successful ANI comparisons: {ani.get('comparisons_succeeded', ani.get('reference_genomes_tested', 0))}"
        )

    lines += [
        "",
        f"3. 16S rRNA EVIDENCE (Primary source: {rrna.get('primary_source')}; DB: NCBI RefSeq 16S Targeted Loci)",
    ]
    if rrna.get("from_reads", {}).get("available"):
        n_rec = rrna["from_reads"].get("recruited_read_alignments") or 0
        n_seq = len(rrna["from_reads"].get("recovered_sequences", []))
        lines.append(f"  [From raw reads] recruited={n_rec:,} alignments, recovered {n_seq} 16S seq(s) via {rrna['from_reads'].get('method')}:")
        for hit in rrna["from_reads"].get("top_hits", [])[:5]:
            lines.append(
                f"    - {hit['species']:<33s} {hit['subject_accession']}  id={hit['pident']:6.2f}%  len={hit['alignment_length']} bp  qcov={hit['query_coverage_pct']:.0f}%"
            )
    if rrna.get("from_assembly", {}).get("available"):
        n_seq = len(rrna["from_assembly"].get("recovered_sequences", []))
        lines.append(f"  [Assembly cross-check] barrnap recovered {n_seq} 16S copy/copies:")
        for hit in rrna["from_assembly"].get("top_hits", [])[:3]:
            lines.append(
                f"    - {hit['species']:<33s} {hit['subject_accession']}  id={hit['pident']:6.2f}%  len={hit['alignment_length']} bp  qcov={hit['query_coverage_pct']:.0f}%"
            )

    lines += ["", "4. rMLST (optional; 53 ribosomal protein subunit loci)"]
    lines.append(f"  Status: {rmlst.get('status')}  method: {rmlst.get('method') or 'n/a'}")
    if rmlst.get("species"):
        lines.append(f"  Call:   {rmlst.get('species')}  support={rmlst.get('support_pct')}")
    if rmlst.get("message"):
        lines.append(f"  Note:   {rmlst.get('message')}")

    lines += ["", "RECONCILIATION NOTES"]
    for note in rec["notes"]:
        lines.append(f"  * {note}")
    if rec["disagreements"]:
        lines += ["", "DISAGREEMENTS / WARNINGS"]
        for item in rec["disagreements"]:
            lines.append(f"  ! {item}")
    else:
        lines.append("  (No cross-evidence conflicts detected.)")
    if tygs["recommended"]:
        lines += ["", "TYGS FOLLOW-UP"]
        lines.append(f"  Submit this isolate to TYGS ({tygs['url']}).")
        for reason in tygs["reasons"]:
            lines.append(f"  * {reason}")
    lines += [
        "",
        "LIMITATIONS",
        "  * 16S cannot resolve sister species in genera such as Bacillus and Pseudomonas.",
        "  * RefSeq organism labels can lag taxonomic revisions (e.g. KT2440 is still often labelled P. putida).",
        "  * A likely-novel call is a screen and still needs dDDH confirmation on TYGS.",
        "=" * 78,
    ]
    report_path = outdir / f"{args.sample}_report.txt"
    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(report_path.read_text(encoding="utf-8"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
