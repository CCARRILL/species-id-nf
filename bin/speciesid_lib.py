#!/usr/bin/env python3
"""Shared helpers for the species-id Nextflow pipeline.

Taxonomy normalisation, FASTA utilities, Mash/16S/ANI parsing, and the
TYGS-inspired reconciliation rules are ported from the validated
species_id.py reference implementation so the Nextflow rewrite keeps the
same scientific behaviour.
"""

from __future__ import annotations

import csv
import gzip
import json
import re
from pathlib import Path
from typing import Any, Iterable, Optional


PIPELINE_VERSION = "1.0.1"


def normalize_species_name(raw: str) -> str:
    """Extract canonical binomial 'Genus species' from an NCBI organism string."""
    if not raw:
        return ""
    s = raw.strip()
    s = re.sub(r"[\[\]]", "", s)
    s = re.sub(r"\s+16S\s+ribosomal\s+RNA.*$", "", s, flags=re.IGNORECASE)
    tokens = s.split()
    if not tokens:
        return ""
    if tokens[0].lower() == "candidatus" and len(tokens) >= 3:
        genus, sp = tokens[1], tokens[2]
        if sp.lower() in {"sp.", "sp", "bacterium", "endosymbiont"}:
            return f"Candidatus {genus} sp."
        return f"Candidatus {genus} {sp}"
    if len(tokens) >= 2:
        genus, sp = tokens[0], tokens[1]
        if sp.lower() in {"sp.", "sp", "bacterium", "genomosp.", "cf.", "aff."}:
            return f"{genus} sp."
        return f"{genus} {sp}"
    return tokens[0]


def extract_genus(species_name: str) -> str:
    tokens = species_name.split()
    if not tokens:
        return ""
    if tokens[0].lower() == "candidatus" and len(tokens) >= 2:
        return f"Candidatus {tokens[1]}"
    return tokens[0]


def is_named_species(species_name: str) -> bool:
    if not species_name:
        return False
    low = species_name.lower()
    if low.endswith(" sp.") or " sp. " in low or low.endswith(" bacterium") or "uncultured" in low:
        return False
    tokens = species_name.split()
    if tokens[0].lower() == "candidatus":
        return len(tokens) >= 3
    return len(tokens) >= 2


def parse_accession_from_sketch_id(sketch_id: str) -> str:
    m = re.match(r"^(GC[AF]_\d+\.\d+)", Path(sketch_id).name)
    return m.group(1) if m else sketch_id


def open_maybe_gzip(path: Path, mode: str = "rt"):
    if str(path).endswith(".gz"):
        return gzip.open(path, mode, encoding=None if "b" in mode else "utf-8", errors=None if "b" in mode else "replace")
    return path.open(mode, encoding=None if "b" in mode else "utf-8", errors=None if "b" in mode else "replace")


def parse_fasta_records(fasta_path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header = None
    seq_parts: list[str] = []
    opener = gzip.open if str(fasta_path).endswith(".gz") else open
    with opener(fasta_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(seq_parts)))
                header = line[1:]
                seq_parts = []
            else:
                seq_parts.append(line)
    if header is not None:
        records.append((header, "".join(seq_parts)))
    return records


def fasta_is_readable(fasta_path: Path) -> tuple[bool, str]:
    """Return whether a FASTA (plain or gzip) decompresses and contains sequence.

    Cached or partially written genomes can look present on disk and still be
    unreadable to skani, which may skip them and exit 0.
    """
    try:
        records = parse_fasta_records(fasta_path)
    except Exception as exc:
        return False, f"could not parse FASTA: {exc}"
    if not records:
        return False, "FASTA contained no records"
    total = sum(len(seq) for _, seq in records)
    if total < 1:
        return False, "FASTA contained no sequence"
    allowed = set("ACGTUNRYSWKMBDHVacgtunryswkmbdhv-.")
    for header, seq in records:
        if not header:
            return False, "FASTA record missing header"
        bad = [ch for ch in seq if ch not in allowed]
        if bad:
            return False, f"FASTA contains non-nucleotide characters in {header}"
    return True, ""


def fasta_stats(fasta_path: Path) -> dict[str, Any]:
    lengths: list[int] = []
    cur_len = 0
    opener = gzip.open if str(fasta_path).endswith(".gz") else open
    with opener(fasta_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur_len > 0:
                    lengths.append(cur_len)
                cur_len = 0
            else:
                cur_len += len(line.strip())
    if cur_len > 0:
        lengths.append(cur_len)
    lengths.sort(reverse=True)
    total = sum(lengths)
    n50 = 0
    acc = 0
    for length in lengths:
        acc += length
        if acc >= total / 2:
            n50 = length
            break
    return {
        "contigs": len(lengths),
        "total_bp": total,
        "n50_bp": n50,
        "largest_contig_bp": lengths[0] if lengths else 0,
    }


def write_fasta(path: Path, records: Iterable[tuple[str, str]]) -> None:
    with path.open("w", encoding="utf-8") as fh:
        for hdr, seq in records:
            fh.write(f">{hdr}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def dump_json(path: Path, data: Any) -> None:
    path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


def load_assembly_report(report_tsv: Path) -> dict[str, dict[str, str]]:
    """Load FRDR/RefSeq assembly_report.txt into an accession lookup.

    The production report has ~539k rows. An in-memory dict is acceptable for
    a one-shot Nextflow process; the reference implementation used SQLite for
    repeated CLI lookups.
    """
    lookup: dict[str, dict[str, str]] = {}
    with report_tsv.open("r", encoding="utf-8", errors="replace") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            acc = (row.get("Assembly_Accession") or row.get("accession") or "").strip()
            if not acc:
                continue
            lookup[acc] = {
                "accession": acc,
                "organism_name": (row.get("Organism_Name") or row.get("organism_name") or "").strip(),
                "submitted_species": (row.get("ANI_Submitted_species") or row.get("submitted_species") or "").strip(),
                "best_ani_organism": (row.get("ANI_Best_ANI_match_Organism") or "").strip(),
                "refseq_category": (row.get("Assembly_Refseq_Category") or row.get("refseq_category") or "").strip(),
                "assembly_level": (row.get("Assembly_Level") or row.get("assembly_level") or "").strip(),
                "ani_comment": (row.get("ANI_Comment") or row.get("ani_comment") or "").strip(),
                "species_tax_id": (row.get("CheckM_species_tax_id") or "").strip(),
            }
    return lookup


def parse_mash_hits(
    mash_tsv: Path,
    report_lookup: dict[str, dict[str, str]],
    max_candidates: int,
    exclude_species: set[str],
) -> dict[str, Any]:
    """Parse mash dist output and collect named candidate species.

    Hits are scanned in batches so a heavily sequenced species (thousands of
    RefSeq genomes) cannot crowd sister species out of the candidate list.
    """
    parsed: list[tuple[float, float, int, int, str]] = []
    with mash_tsv.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            ref_id = parts[1]
            dist = float(parts[2])
            pval = float(parts[3])
            shared = parts[4].split("/")
            h_shared = int(shared[0])
            h_total = int(shared[1]) if len(shared) > 1 else 0
            parsed.append((dist, pval, h_shared, h_total, ref_id))

    parsed.sort(key=lambda x: (x[0], -x[2]))
    hits: list[dict[str, Any]] = []
    species_best: dict[str, dict[str, Any]] = {}
    named_species_count = 0
    excluded_norm = {s.lower() for s in exclude_species}

    batch_size = 500
    max_scan = min(len(parsed), 15000)
    for start_idx in range(0, max_scan, batch_size):
        batch = parsed[start_idx : start_idx + batch_size]
        for dist, pval, h_shared, h_total, ref_id in batch:
            acc = parse_accession_from_sketch_id(ref_id)
            meta = report_lookup.get(acc, {})
            org = meta.get("organism_name") or ""
            sub_sp = meta.get("submitted_species") or ""
            sp_from_sub = normalize_species_name(sub_sp)
            sp_norm = sp_from_sub if is_named_species(sp_from_sub) else normalize_species_name(org)
            if not sp_norm:
                sp_norm = "Unknown"
            if sp_norm.lower() in excluded_norm:
                continue
            hit = {
                "accession": acc,
                "sketch_id": ref_id,
                "distance": round(dist, 6),
                "approx_ani_pct": round((1.0 - dist) * 100.0, 2),
                "pvalue": pval,
                "shared_hashes": f"{h_shared}/{h_total}",
                "shared_hashes_num": h_shared,
                "organism_name": org,
                "species": sp_norm,
                "genus": extract_genus(sp_norm),
                "refseq_category": meta.get("refseq_category", ""),
                "assembly_level": meta.get("assembly_level", ""),
                "is_type_comment": "type_strain" in (meta.get("ani_comment") or "").lower(),
            }
            if len(hits) < 25:
                hits.append(hit)
            if sp_norm not in species_best:
                species_best[sp_norm] = hit
                if is_named_species(sp_norm):
                    named_species_count += 1
        if named_species_count >= max_candidates and len(hits) >= 20:
            break

    candidate_species = [sp for sp in species_best.keys() if is_named_species(sp)][:max_candidates]
    return {
        "total_hits_within_max_dist": len(parsed),
        "excluded_species": sorted(exclude_species),
        "top_hits": hits[:20],
        "species_summary": list(species_best.values())[:15],
        "candidate_species": candidate_species,
        "best_hit": hits[0] if hits else None,
    }


def filter_barrnap_16s(gff_text: str, raw_fna: Path, out_fna: Path, min_len: int) -> list[dict[str, Any]]:
    """Keep 16S rRNA sequences from barrnap output (GFF3 coords or header tags)."""
    coord_keys: set[str] = set()
    for line in gff_text.splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 9:
            continue
        attrs = parts[8].lower()
        if "16s_rrna" in attrs or "16s ribosomal rna" in attrs:
            seqid, start_1, end_1, strand = parts[0], int(parts[3]), int(parts[4]), parts[6]
            coord_keys.add(f"{seqid}:{start_1 - 1}-{end_1}({strand})")
            coord_keys.add(f"{seqid}:{start_1}-{end_1}({strand})")

    kept: list[tuple[str, str]] = []
    fallback: list[tuple[str, str]] = []
    if raw_fna.exists() and raw_fna.stat().st_size > 0:
        for hdr, seq in parse_fasta_records(raw_fna):
            tok0 = hdr.split()[0]
            is_16s = ("16s_rrna" in hdr.lower()) or (tok0 in coord_keys)
            if is_16s:
                if len(seq) >= min_len:
                    kept.append((hdr, seq))
                elif len(seq) >= 400:
                    fallback.append((hdr, seq))
    chosen = kept if kept else fallback
    chosen.sort(key=lambda x: len(x[1]), reverse=True)
    with out_fna.open("w", encoding="utf-8") as fh:
        for i, (hdr, seq) in enumerate(chosen, 1):
            fh.write(f">16S_{i} {hdr} len={len(seq)}\n")
            for j in range(0, len(seq), 80):
                fh.write(seq[j : j + 80] + "\n")
    return [{"id": f"16S_{i}", "header": hdr, "length_bp": len(seq)} for i, (hdr, seq) in enumerate(chosen, 1)]


def parse_blast_16s(blast_tsv: Path, exclude_species: set[str]) -> list[dict[str, Any]]:
    excluded_norm = {s.lower() for s in exclude_species}
    hits: list[dict[str, Any]] = []
    if not blast_tsv.exists() or blast_tsv.stat().st_size == 0:
        return hits
    with blast_tsv.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 10:
                continue
            qseqid, sseqid = parts[0], parts[1]
            pident = float(parts[2])
            aln_len = int(parts[3])
            qlen = int(parts[4])
            slen = int(parts[5])
            qcovs = float(parts[6])
            evalue = float(parts[7])
            bitscore = float(parts[8])
            stitle = parts[9]
            stitle_clean = re.sub(r"^\S+\s+", "", stitle) if stitle.startswith(sseqid) else stitle
            sp = normalize_species_name(stitle_clean)
            if sp.lower() in excluded_norm:
                continue
            hits.append({
                "query_id": qseqid,
                "subject_accession": sseqid,
                "pident": round(pident, 3),
                "alignment_length": aln_len,
                "query_length": qlen,
                "subject_length": slen,
                "query_coverage_pct": round(qcovs, 2),
                "evalue": evalue,
                "bitscore": bitscore,
                "subject_title": stitle_clean,
                "species": sp,
                "genus": extract_genus(sp),
            })
    hits.sort(key=lambda h: (h["alignment_length"] >= 800, h["pident"], h["bitscore"]), reverse=True)
    return hits


def candidate_species_from_16s(hits: list[dict[str, Any]], max_cand: int) -> list[str]:
    seen: list[str] = []
    for hit in hits:
        sp = hit["species"]
        if is_named_species(sp) and sp not in seen:
            seen.append(sp)
            if len(seen) >= max_cand:
                break
    return seen


def reconcile_evidence(
    mash_res: dict[str, Any],
    rrna_res: dict[str, Any],
    ani_res: dict[str, Any],
    thresholds: dict[str, Any],
    rmlst_res: Optional[dict[str, Any]] = None,
) -> dict[str, Any]:
    """Combine independent evidence into a species verdict.

    ANI is the primary species-level decider (Goris 2007; Richter &
    Rossello-Mora 2009; Jain 2018). Mash is a fast screen. 16S corroborates
    genus and flags contamination, but cannot resolve many sister species.
    Optional rMLST is reported alongside and can flag disagreement; it never
    decides a species call on its own.
    """
    ani_sp_th = float(thresholds["ani_species_pct"])
    ani_low_th = float(thresholds["ani_borderline_low_pct"])
    ani_min_af = float(thresholds["ani_min_aligned_fraction_pct"])
    ani_margin = float(thresholds["ani_multi_species_margin_pct"])
    mash_sp_th = float(thresholds["mash_species_distance"])
    mash_bdr_th = float(thresholds["mash_borderline_distance"])
    r16s_sp_th = float(thresholds["rrna16s_species_pct"])
    r16s_gen_th = float(thresholds["rrna16s_genus_pct"])

    mash_best = mash_res.get("best_hit")
    ani_hits = ani_res.get("hits", [])
    ani_best = ani_res.get("best_hit")
    r16s_best = rrna_res.get("primary_best_hit")

    notes: list[str] = []
    disagreements: list[str] = []

    valid_ani_hits = [h for h in ani_hits if h["max_align_fraction_pct"] >= ani_min_af]
    best_valid_ani = valid_ani_hits[0] if valid_ani_hits else None

    above_th_species: dict[str, dict[str, Any]] = {}
    for hit in valid_ani_hits:
        if hit["ani_pct"] >= ani_sp_th and hit["species"] not in above_th_species:
            above_th_species[hit["species"]] = hit

    verdict = "ambiguous / check manually"
    called_species: Optional[str] = None
    confidence = "low"

    # Incomplete ANI evidence must never be read as novelty. A failed download
    # or comparison means "not compared", not "compared and below threshold".
    download_failures = list(ani_res.get("download_failures") or [])
    query_failures = list(ani_res.get("query_failures") or [])
    comparison_failures = list(ani_res.get("comparison_failures") or [])
    if "comparisons_succeeded" in ani_res:
        comparisons_succeeded = int(ani_res.get("comparisons_succeeded") or 0)
    else:
        comparisons_succeeded = len(ani_hits)
    incomplete_ani = bool(download_failures or query_failures or comparison_failures)
    min_comparisons = int(thresholds.get("ani_min_successful_comparisons", 1))
    viable_reference_set = comparisons_succeeded >= min_comparisons

    if best_valid_ani and best_valid_ani["ani_pct"] >= ani_sp_th:
        top_sp = best_valid_ani["species"]
        top_ani = best_valid_ani["ani_pct"]

        competing = [
            (sp, h) for sp, h in above_th_species.items()
            if sp.lower() != top_sp.lower() and (top_ani - h["ani_pct"]) <= ani_margin
        ]
        other_above = [
            (sp, h) for sp, h in above_th_species.items()
            if sp.lower() != top_sp.lower()
        ]

        if competing:
            verdict = "ambiguous / check manually"
            called_species = top_sp
            confidence = "ambiguous"
            comp_str = ", ".join(f"{sp} ({h['ani_pct']:.2f}%)" for sp, h in competing)
            disagreements.append(
                f"Multiple distinct species exceed the {ani_sp_th:.1f}% ANI threshold within {ani_margin:.1f}% of the top hit: "
                f"{top_sp} ({top_ani:.2f}%) vs {comp_str}."
            )
        else:
            verdict = f"confirmed {top_sp}"
            called_species = top_sp
            confidence = "high"
            if other_above:
                other_str = ", ".join(f"{sp} ({h['ani_pct']:.2f}%)" for sp, h in other_above)
                notes.append(
                    f"Note: another species also exceeded {ani_sp_th:.1f}% ANI but was >{ani_margin:.1f}% below the top hit: {other_str}."
                )
            if not best_valid_ani.get("is_type_strain"):
                notes.append(
                    f"Top ANI reference ({best_valid_ani['accession']}) is a RefSeq reference genome rather than an annotated type strain; verify type-strain availability if formal taxonomic assignment is required."
                )

        if mash_best:
            if mash_best["species"].lower() == top_sp.lower() and mash_best["distance"] <= mash_sp_th:
                notes.append(
                    f"Mash agrees: top hit is {mash_best['species']} (D={mash_best['distance']:.5f} <= {mash_sp_th})."
                )
            elif any(
                s["species"].lower() == top_sp.lower() and s["distance"] <= mash_sp_th
                for s in mash_res.get("species_summary", [])
            ):
                notes.append(
                    f"Mash supports {top_sp} within D <= {mash_sp_th}, though the single closest Mash sketch was {mash_best['species']} (D={mash_best['distance']:.5f})."
                )
            else:
                disagreements.append(
                    f"Mash-vs-ANI discrepancy: top Mash hit is {mash_best['species']} (D={mash_best['distance']:.5f}) whereas top ANI hit is {top_sp} ({top_ani:.2f}%)."
                )
                if mash_best["genus"].lower() != best_valid_ani["genus"].lower():
                    verdict = "ambiguous / check manually"
                    confidence = "ambiguous"

        if r16s_best:
            r_sp = r16s_best["species"]
            r_gen = r16s_best["genus"]
            r_id = r16s_best["pident"]
            if r_sp.lower() == top_sp.lower() and r_id >= r16s_sp_th:
                notes.append(
                    f"16S ({rrna_res['primary_source']}) agrees: {r_sp} at {r_id:.2f}% identity (>= {r16s_sp_th}%)."
                )
            elif r_gen.lower() == best_valid_ani["genus"].lower() and r_id >= r16s_sp_th:
                notes.append(
                    f"16S ({rrna_res['primary_source']}) corroborates genus {r_gen} (top 16S hit: {r_sp} at {r_id:.2f}%); "
                    f"shared >={r16s_sp_th}% 16S identity across congeneric sister species is a known limitation of 16S resolution, so ANI ({top_ani:.2f}% to {top_sp}) governs the species call."
                )
            elif r_gen.lower() == best_valid_ani["genus"].lower() and r_id < r16s_sp_th:
                disagreements.append(
                    f"16S identity ({r_id:.2f}% to {r_sp}) is below the {r16s_sp_th}% species threshold despite ANI={top_ani:.2f}% to {top_sp}."
                )
            else:
                disagreements.append(
                    f"Genus-level 16S-vs-ANI conflict: 16S ({rrna_res['primary_source']}) matched {r_sp} ({r_id:.2f}%), "
                    f"different genus from ANI winner {top_sp} ({top_ani:.2f}%) — check for mixed culture / contamination."
                )
                verdict = "ambiguous / check manually"
                confidence = "ambiguous"
        else:
            notes.append("16S rRNA was not recovered; call relies on Mash + ANI.")
            disagreements.append(
                "16S rRNA was not recovered, so the contamination/genus cross-check is incomplete."
            )

    elif best_valid_ani and best_valid_ani["ani_pct"] >= ani_low_th:
        verdict = "ambiguous / check manually"
        called_species = best_valid_ani["species"]
        confidence = "borderline"
        notes.append(
            f"Best ANI is in the borderline transition zone ({ani_low_th:.1f}%-{ani_sp_th:.1f}%): "
            f"{best_valid_ani['species']} at {best_valid_ani['ani_pct']:.2f}% (AF={best_valid_ani['max_align_fraction_pct']:.1f}%). "
            "Could represent a divergent member of the species or an incipient/novel sister species; inspect dDDH / TYGS."
        )

    elif ani_best and ani_best["ani_pct"] >= ani_sp_th and ani_best["max_align_fraction_pct"] < ani_min_af:
        verdict = "ambiguous / check manually"
        called_species = ani_best["species"]
        confidence = "low_af"
        disagreements.append(
            f"Top ANI is {ani_best['ani_pct']:.2f}% to {ani_best['species']}, but aligned fraction is only "
            f"{ani_best['max_align_fraction_pct']:.1f}% (< {ani_min_af:.1f}% required) — check assembly completeness or contamination."
        )

    else:
        closest_ani_desc = (
            f"{ani_best['species']} ({ani_best['ani_pct']:.2f}%, AF={ani_best['max_align_fraction_pct']:.1f}%)"
            if ani_best
            else "no reference genome above 15% aligned fraction"
        )
        if mash_best and mash_best["distance"] <= mash_sp_th and is_named_species(mash_best["species"]):
            verdict = "ambiguous / check manually"
            called_species = mash_best["species"]
            confidence = "ambiguous"
            disagreements.append(
                f"Mash found a close RefSeq genome ({mash_best['species']}, {mash_best['accession']}, D={mash_best['distance']:.5f} <= {mash_sp_th}), "
                f"but no NCBI type/reference genome reached {ani_low_th:.1f}% ANI (closest: {closest_ani_desc}). "
                "This can happen if the species lacks a type-strain genome in NCBI RefSeq or if the RefSeq genome is mislabeled."
            )
        elif incomplete_ani or not viable_reference_set:
            # Absence of a successful comparison is not evidence of novelty.
            verdict = "ambiguous / check manually"
            called_species = None
            confidence = "incomplete_references"
            failed_bits = []
            if download_failures:
                failed_bits.append("download failed for " + ", ".join(download_failures))
            if query_failures:
                failed_bits.append("NCBI query failed for " + ", ".join(query_failures))
            if comparison_failures:
                failed_bits.append("ANI comparison failed for " + ", ".join(comparison_failures))
            if not viable_reference_set:
                failed_bits.append(
                    f"minimum viable reference set not met ({comparisons_succeeded} successful ANI comparison(s); need >= {min_comparisons})"
                )
            disagreements.append(
                "ANI reference set is incomplete, so a likely-novel call is not allowed. "
                + "; ".join(failed_bits)
                + f". Closest successful comparison: {closest_ani_desc}."
            )
        else:
            verdict = "likely novel species"
            called_species = None
            confidence = "high" if (not mash_best or mash_best["distance"] > mash_bdr_th) else "moderate"
            notes.append(
                f"All tested NCBI type/reference genomes fell below the {ani_low_th:.1f}% ANI lower boundary (closest: {closest_ani_desc})."
            )
            if mash_best:
                if mash_best["distance"] > mash_sp_th:
                    notes.append(
                        f"Mash corroborates novelty: closest RefSeq genome is {mash_best['species']} ({mash_best['accession']}) at D={mash_best['distance']:.5f} (> {mash_sp_th})."
                    )
                else:
                    notes.append(
                        f"Mash closest RefSeq genome is an unnamed taxon ({mash_best['species']}, {mash_best['accession']}, D={mash_best['distance']:.5f}); no named species matched within D <= {mash_sp_th}."
                    )
            else:
                notes.append("Mash corroborates novelty: no RefSeq genome within the Mash screen distance.")

            if r16s_best:
                if r16s_best["pident"] < r16s_gen_th:
                    notes.append(
                        f"16S ({rrna_res['primary_source']}) is {r16s_best['pident']:.2f}% to {r16s_best['species']} (< {r16s_gen_th}%), suggesting a potentially novel genus as well."
                    )
                elif r16s_best["pident"] < r16s_sp_th:
                    notes.append(
                        f"16S ({rrna_res['primary_source']}) corroborates novel species within genus {r16s_best['genus']}: "
                        f"{r16s_best['pident']:.2f}% to {r16s_best['species']} (< {r16s_sp_th}%)."
                    )
                else:
                    notes.append(
                        f"16S ({rrna_res['primary_source']}) is >= {r16s_sp_th}% ({r16s_best['pident']:.2f}% to {r16s_best['species']}) despite ANI < {ani_low_th:.1f}%; "
                        "high 16S conservation between distinct species is well-documented (e.g. Bacillus, Pseudomonas, Enterobacterales), and whole-genome ANI governs species novelty."
                    )

    if rrna_res.get("reads_vs_assembly_genus_agree") is False:
        disagreements.append(
            "16S recovered from raw reads and 16S from the assembly matched different genera — inspect for contamination or mixed reads."
        )

    if incomplete_ani and verdict.startswith("confirmed "):
        notes.append(
            "ANI reference set was incomplete ("
            + ", ".join(download_failures + query_failures + comparison_failures)
            + "), but a successful comparison already confirmed the species. Review the missing references before treating the call as exhaustive."
        )
    elif incomplete_ani and verdict == "likely novel species":
        # Belt and braces: novelty is unreachable if any reference step failed.
        verdict = "ambiguous / check manually"
        confidence = "incomplete_references"
        disagreements.append(
            "ANI reference set is incomplete, so a likely-novel call is not allowed."
        )

    if not rrna_res.get("primary_best_hit") and verdict == "likely novel species":
        notes.append("16S rRNA was not recovered; novelty rests on complete ANI and Mash evidence only.")

    # Optional rMLST: report alongside other evidence; never decide alone.
    rmlst_res = rmlst_res or {"status": "not_run"}
    rmlst_status = rmlst_res.get("status", "not_run")
    if rmlst_status == "ok" and rmlst_res.get("species"):
        r_sp = rmlst_res["species"]
        r_gen = rmlst_res.get("genus") or extract_genus(r_sp)
        support = rmlst_res.get("support_pct")
        support_txt = f" (support {support:.1f}%)" if isinstance(support, (int, float)) else ""
        notes.append(f"rMLST ({rmlst_res.get('method', 'unknown')}) called {r_sp}{support_txt}.")
        compare_sp = called_species or (best_valid_ani["species"] if best_valid_ani else None) or (mash_best["species"] if mash_best else None)
        if compare_sp:
            if r_sp.lower() == compare_sp.lower():
                notes.append(f"rMLST agrees with the working species call ({compare_sp}).")
            elif extract_genus(compare_sp).lower() == r_gen.lower():
                disagreements.append(
                    f"rMLST species ({r_sp}) differs from the working call ({compare_sp}) but agrees at genus level; 16S/rMLST can both struggle with sister species, so ANI remains the species-level decider."
                )
            else:
                disagreements.append(
                    f"Genus-level rMLST conflict: rMLST called {r_sp} whereas the working call is {compare_sp}."
                )
                if verdict.startswith("confirmed "):
                    verdict = "ambiguous / check manually"
                    confidence = "ambiguous"
    elif rmlst_status in {"skipped", "not_configured", "not_run"}:
        notes.append(rmlst_res.get("message") or "rMLST stage was not run (optional; off by default).")
    elif rmlst_status == "error":
        notes.append(
            "rMLST stage failed and was ignored so the rest of the identification could finish: "
            + (rmlst_res.get("message") or "unknown error")
        )

    return {
        "verdict": verdict,
        "called_species": called_species,
        "confidence": confidence,
        "thresholds_used": thresholds,
        "notes": notes,
        "disagreements": disagreements,
        "rmlst_status": rmlst_status,
        "reference_download_failures": download_failures,
        "reference_query_failures": query_failures,
        "reference_comparison_failures": comparison_failures,
        "ani_comparisons_succeeded": comparisons_succeeded,
        "incomplete_ani_evidence": incomplete_ani or not viable_reference_set,
    }
