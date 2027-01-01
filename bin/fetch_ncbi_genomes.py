#!/usr/bin/env python3
"""Fetch NCBI type-strain / reference genomes for ANI, or use a local fixture dir.

Query shapes match the validated species_id.py reference:
  1. RefSeq type strains: filters.from_type=true
  2. RefSeq reference assemblies: filters.reference_only=true
  3. Any GenBank type strain as fallback
  4. Congeneric type strains when few candidates are available
"""

from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import os
import shutil
import sys
import urllib.parse
import zipfile
from pathlib import Path
from typing import Any, Optional

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ncbi_http import NcbiClient, NcbiRequestError  # noqa: E402
from speciesid_lib import (  # noqa: E402
    dump_json,
    extract_genus,
    fasta_is_readable,
    is_named_species,
    normalize_species_name,
)

NCBI_DATASETS_API = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome"


CLIENT = NcbiClient()


def http_get_json(url: str) -> tuple[Optional[dict[str, Any]], Optional[str]]:
    """Return (json, error). error is set only when the request itself failed.

    A successful empty report is (dict_or_None, None), which is distinct from a
    rate-limit or network failure.
    """
    try:
        return CLIENT.get_json(url), None
    except NcbiRequestError as exc:
        # A successful empty report is HTTP 200 with no assemblies. HTTP 400/404
        # is a failed search, not evidence that the species has no references.
        return None, str(exc)
    except Exception as exc:
        return None, str(exc)


def assembly_rank_key(report: dict[str, Any]) -> tuple:
    info = report.get("assembly_info", {})
    is_type = 1 if report.get("type_material") else 0
    refseq_cat = (info.get("refseq_category") or "").lower()
    is_ref = 1 if "reference" in refseq_cat else 0
    level_order = {"complete genome": 4, "chromosome": 3, "scaffold": 2, "contig": 1}
    lvl = level_order.get((info.get("assembly_level") or "").lower(), 0)
    is_gcf = 1 if str(report.get("accession", "")).startswith("GCF_") else 0
    return (is_type, is_ref, is_gcf, lvl)


def query_ncbi_candidate_genomes(
    species_list: list[str],
    fallback_genera: list[str],
    exclude_species: set[str],
    max_per_species: int,
    max_genus_neighbors: int,
) -> tuple[list[dict[str, Any]], list[str]]:
    selected: dict[str, dict[str, Any]] = {}
    query_failures: list[str] = []
    excluded_norm = {s.lower() for s in exclude_species}

    def add_report(rep: dict[str, Any], queried_for: str) -> bool:
        acc = rep.get("accession", "")
        if not acc or acc in selected:
            return False
        org_name = rep.get("organism", {}).get("organism_name", "")
        sp = normalize_species_name(org_name)
        if sp.lower() in excluded_norm:
            return False
        tm = rep.get("type_material") or {}
        info = rep.get("assembly_info", {})
        selected[acc] = {
            "accession": acc,
            "organism_name": org_name,
            "species": sp,
            "genus": extract_genus(sp),
            "tax_id": rep.get("organism", {}).get("tax_id"),
            "is_type_strain": bool(tm),
            "type_display": tm.get("type_display_text", ""),
            "refseq_category": info.get("refseq_category", ""),
            "assembly_level": info.get("assembly_level", ""),
            "queried_for": queried_for,
        }
        return True

    for sp in species_list:
        if sp.lower() in excluded_norm:
            continue
        enc = urllib.parse.quote(sp)
        reports: list[dict[str, Any]] = []
        j, err = http_get_json(
            f"{NCBI_DATASETS_API}/taxon/{enc}/dataset_report?filters.assembly_source=refseq&filters.from_type=true&filters.exclude_atypical=true&page_size=10"
        )
        if err:
            query_failures.append(f"{sp} type-strain query ({err})")
        if j and j.get("reports"):
            reports.extend(j["reports"])
        if len(reports) < max_per_species:
            j2, err2 = http_get_json(
                f"{NCBI_DATASETS_API}/taxon/{enc}/dataset_report?filters.assembly_source=refseq&filters.reference_only=true&page_size=5"
            )
            if err2:
                query_failures.append(f"{sp} reference query ({err2})")
            if j2 and j2.get("reports"):
                reports.extend(j2["reports"])
        if not reports:
            j3, err3 = http_get_json(
                f"{NCBI_DATASETS_API}/taxon/{enc}/dataset_report?filters.from_type=true&page_size=5"
            )
            if err3:
                query_failures.append(f"{sp} GenBank type query ({err3})")
            if j3 and j3.get("reports"):
                reports.extend(j3["reports"])

        by_acc = {r.get("accession"): r for r in reports if r.get("accession")}
        ranked = sorted(by_acc.values(), key=assembly_rank_key, reverse=True)
        added = 0
        for r in ranked:
            if add_report(r, sp):
                added += 1
                if added >= max_per_species:
                    break
        print(f"NCBI Datasets for '{sp}': selected {added} genome(s)")

    if fallback_genera and (len(selected) < 4 or exclude_species):
        for genus in fallback_genera[:2]:
            enc = urllib.parse.quote(genus)
            j, err = http_get_json(
                f"{NCBI_DATASETS_API}/taxon/{enc}/dataset_report?filters.assembly_source=refseq&filters.from_type=true&filters.exclude_atypical=true&page_size=40"
            )
            if err:
                query_failures.append(f"genus:{genus} type-strain query ({err})")
                continue
            if not j or not j.get("reports"):
                continue
            ranked = sorted(j["reports"], key=assembly_rank_key, reverse=True)
            seen_sp = {v["species"] for v in selected.values()}
            added = 0
            for r in ranked:
                sp = normalize_species_name(r.get("organism", {}).get("organism_name", ""))
                if not is_named_species(sp) or sp in seen_sp or sp.lower() in excluded_norm:
                    continue
                if add_report(r, f"genus:{genus}"):
                    seen_sp.add(sp)
                    added += 1
                    if added >= max_genus_neighbors:
                        break
            print(f"Added {added} congeneric type-strain genome(s) for genus '{genus}'")

    return list(selected.values()), query_failures


def download_genome(acc: str, dest: Path) -> tuple[bool, str]:
    url = f"{NCBI_DATASETS_API}/accession/{urllib.parse.quote(acc)}/download?include_annotation_type=GENOME_FASTA"
    try:
        raw = CLIENT.get(url, timeout=120, accept="application/zip")
    except Exception as exc:
        return False, str(exc)
    try:
        with zipfile.ZipFile(io.BytesIO(raw)) as zf:
            fna_members = [m for m in zf.namelist() if m.endswith(".fna")]
            if not fna_members:
                return False, "download zip contained no .fna"
            tmp = dest.with_suffix(".gz.tmp")
            with zf.open(fna_members[0]) as src, gzip.open(tmp, "wb", compresslevel=5) as dst:
                shutil.copyfileobj(src, dst)
            tmp.replace(dest)
            return True, ""
    except Exception as exc:
        print(f"Download error for {acc}: {exc}", file=sys.stderr)
        return False, str(exc)


def load_local_refs(local_dir: Path, exclude_species: set[str]) -> list[dict[str, Any]]:
    meta_path = local_dir / "references.tsv"
    selected = []
    excluded_norm = {s.lower() for s in exclude_species}
    if meta_path.exists():
        with meta_path.open("r", encoding="utf-8") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                sp = normalize_species_name(row.get("species") or row.get("organism_name") or "")
                if sp.lower() in excluded_norm:
                    continue
                fasta = local_dir / row["fasta"]
                selected.append({
                    "accession": row.get("accession") or fasta.stem,
                    "organism_name": row.get("organism_name") or sp,
                    "species": sp,
                    "genus": extract_genus(sp),
                    "is_type_strain": str(row.get("is_type_strain", "")).lower() in {"1", "true", "yes"},
                    "type_display": row.get("type_display", ""),
                    "refseq_category": row.get("refseq_category", "reference"),
                    "assembly_level": row.get("assembly_level", ""),
                    "queried_for": "local_fixture",
                    "local_fasta": str(fasta),
                })
        return selected

    for fasta in sorted(local_dir.glob("*.fna")) + sorted(local_dir.glob("*.fasta")):
        selected.append({
            "accession": fasta.stem,
            "organism_name": fasta.stem,
            "species": fasta.stem,
            "genus": fasta.stem.split("_")[0],
            "is_type_strain": True,
            "type_display": "local fixture",
            "refseq_category": "reference",
            "assembly_level": "contig",
            "queried_for": "local_fixture",
            "local_fasta": str(fasta),
        })
    return selected


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--mash-json", required=True)
    p.add_argument("--rrna-json", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--cache-dir", default="")
    p.add_argument("--local-refs", default="")
    p.add_argument("--max-per-species", type=int, default=2)
    p.add_argument("--max-genus-neighbors", type=int, default=6)
    p.add_argument("--exclude-species", action="append", default=[])
    p.add_argument("--ncbi-api-key", default="")
    p.add_argument("--simulate-download-failure", action="append", default=[],
                   help="Accession to treat as a failed download (regression testing).")
    p.add_argument("--out-json", required=True)
    p.add_argument("--out-list", required=True)
    args = p.parse_args()

    global CLIENT
    CLIENT = NcbiClient(api_key=args.ncbi_api_key or os.environ.get("NCBI_API_KEY") or "")

    mash = json.loads(Path(args.mash_json).read_text())
    rrna = json.loads(Path(args.rrna_json).read_text())
    exclude = {s.strip() for s in args.exclude_species if s and s.strip()}

    cand_species: list[str] = []
    for sp in mash.get("candidate_species", []) + rrna.get("candidate_species", []):
        if sp not in cand_species:
            cand_species.append(sp)

    fallback_genera: list[str] = []
    if mash.get("best_hit") and mash["best_hit"].get("genus"):
        fallback_genera.append(mash["best_hit"]["genus"])
    if rrna.get("primary_best_hit") and rrna["primary_best_hit"].get("genus"):
        g = rrna["primary_best_hit"]["genus"]
        if g not in fallback_genera:
            fallback_genera.append(g)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    cache_dir = Path(args.cache_dir) if args.cache_dir else outdir / "cache"
    cache_dir.mkdir(parents=True, exist_ok=True)

    query_failures: list[str] = []
    if args.local_refs:
        candidates = load_local_refs(Path(args.local_refs), exclude)
    else:
        candidates, query_failures = query_ncbi_candidate_genomes(
            cand_species, fallback_genera, exclude, args.max_per_species, args.max_genus_neighbors
        )

    simulate_fail = {a.strip() for a in args.simulate_download_failure if a and a.strip()}
    ref_files: list[str] = []
    kept: list[dict[str, Any]] = []
    outcomes: list[dict[str, Any]] = []
    download_failures: list[str] = []
    for gm in candidates:
        dest = outdir / f"{gm['accession']}.fna.gz"
        outcome = {
            "accession": gm["accession"],
            "species": gm.get("species", ""),
            "status": "pending",
            "detail": "",
        }
        if gm["accession"] in simulate_fail:
            outcome["status"] = "download_failed"
            outcome["detail"] = "simulated download failure"
            download_failures.append(gm["accession"])
            outcomes.append(outcome)
            print(f"WARNING: simulated download failure for {gm['accession']}", file=sys.stderr)
            continue

        if gm.get("local_fasta"):
            src = Path(gm["local_fasta"])
            if not src.exists():
                outcome["status"] = "download_failed"
                outcome["detail"] = f"local reference missing: {src}"
                download_failures.append(gm["accession"])
                outcomes.append(outcome)
                continue
            if str(src).endswith(".gz"):
                shutil.copyfile(src, dest)
            else:
                with src.open("rb") as inf, gzip.open(dest, "wb") as out:
                    shutil.copyfileobj(inf, out)
            readable, read_detail = fasta_is_readable(dest)
            if not readable:
                outcome["status"] = "download_failed"
                outcome["detail"] = read_detail
                download_failures.append(gm["accession"])
                outcomes.append(outcome)
                continue
            gm["fasta_path"] = dest.name
            gm["fetch_status"] = "local"
            ref_files.append(dest.name)
            kept.append(gm)
            outcome["status"] = "local"
            outcomes.append(outcome)
            continue

        cached = cache_dir / f"{gm['accession']}.fna.gz"
        used_cache = False
        if cached.exists() and cached.stat().st_size > 1000:
            ok_cache, cache_detail = fasta_is_readable(cached)
            if ok_cache:
                shutil.copyfile(cached, dest)
                outcome["status"] = "cached"
                used_cache = True
            else:
                print(
                    f"WARNING: cached genome {gm['accession']} is unreadable ({cache_detail}); re-downloading",
                    file=sys.stderr,
                )
                cached.unlink(missing_ok=True)
        if not used_cache:
            ok, detail = download_genome(gm["accession"], dest)
            if ok:
                readable, read_detail = fasta_is_readable(dest)
                if not readable:
                    ok = False
                    detail = read_detail
            if ok:
                shutil.copyfile(dest, cached)
                outcome["status"] = "downloaded"
            else:
                outcome["status"] = "download_failed"
                outcome["detail"] = detail
                download_failures.append(gm["accession"])
                outcomes.append(outcome)
                print(f"WARNING: could not fetch {gm['accession']}: {detail}", file=sys.stderr)
                continue
        readable, read_detail = fasta_is_readable(dest)
        if not readable:
            outcome["status"] = "download_failed"
            outcome["detail"] = read_detail
            download_failures.append(gm["accession"])
            outcomes.append(outcome)
            print(f"WARNING: reference {gm['accession']} is not readable FASTA: {read_detail}", file=sys.stderr)
            continue
        gm["fasta_path"] = dest.name
        gm["fetch_status"] = outcome["status"]
        ref_files.append(dest.name)
        kept.append(gm)
        outcomes.append(outcome)

    Path(args.out_list).write_text("\n".join(ref_files) + ("\n" if ref_files else ""), encoding="utf-8")
    dump_json(Path(args.out_json), {
        "queried_species": cand_species,
        "fallback_genera": fallback_genera,
        "excluded_species": sorted(exclude),
        "genomes": kept,
        "genomes_selected": len(candidates),
        "outcomes": outcomes,
        "download_failures": download_failures,
        "query_failures": query_failures,
    })
    print(
        f"Prepared {len(kept)}/{len(candidates)} reference genome(s) for skani; "
        f"download_failures={len(download_failures)} query_failures={len(query_failures)}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
