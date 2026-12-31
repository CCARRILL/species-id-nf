#!/usr/bin/env python3
"""Local rMLST allele calling against a user-supplied database.

The rMLST database is licensed by Oxford University Innovation and must not be
redistributed. This script never downloads it. The user points --db at a
directory they obtained after registering with PubMLST.

Expected layout (any of these is accepted):
  <db>/alleles.fasta          concatenated alleles, headers like BACT000001_12
  <db>/*.fasta|*.fas|*.tfa    per-locus allele files (ConFindr-style)
  <db>/profiles.tsv           optional: species/rST plus BACT* allele columns

Species assignment uses exact allele matches and, when profiles.tsv is present,
the species with the highest allele support. PubMLST treats >90% allele support
for a single species node as high confidence.
"""

from __future__ import annotations

import argparse
import csv
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from speciesid_lib import dump_json, extract_genus, normalize_species_name, parse_fasta_records  # noqa: E402


LOCUS_PREFIXES = ("BACT", "RMLST", "rps")


def find_allele_fastas(db: Path) -> list[Path]:
    if (db / "alleles.fasta").exists():
        return [db / "alleles.fasta"]
    files = []
    for pat in ("*.fasta", "*.fas", "*.fa", "*.fna", "*.tfa"):
        files.extend(sorted(db.glob(pat)))
        files.extend(sorted((db / "alleles").glob(pat)) if (db / "alleles").exists() else [])
    # Ignore profiles or metadata accidentally named .fa
    return [f for f in files if f.name.lower() not in {"profiles.fa"}]


def concat_alleles(fastas: list[Path], dest: Path) -> int:
    n = 0
    with dest.open("w", encoding="utf-8") as out:
        for fa in fastas:
            for hdr, seq in parse_fasta_records(fa):
                token = hdr.split()[0]
                out.write(f">{token}\n")
                for i in range(0, len(seq), 80):
                    out.write(seq[i : i + 80] + "\n")
                n += 1
    return n


def parse_locus_allele(subject: str) -> tuple[str, str]:
    token = subject.split()[0]
    if "_" in token:
        locus, allele = token.rsplit("_", 1)
        return locus, allele
    return token, ""


def load_profiles(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open("r", encoding="utf-8") as fh:
        dialect = csv.Sniffer().sniff(fh.read(2048), delimiters="\t,")
        fh.seek(0)
        return list(csv.DictReader(fh, dialect=dialect))


def call_species_from_profiles(exact: dict[str, str], profiles: list[dict[str, str]]) -> tuple[str, float, str]:
    if not profiles or not exact:
        return "", 0.0, ""
    best_sp = ""
    best_score = -1
    best_id = ""
    locus_cols = [c for c in profiles[0].keys() if c.upper().startswith("BACT") or c.lower().startswith("rps")]
    species_col = next((c for c in profiles[0].keys() if c.lower() in {"species", "taxon", "organism"}), None)
    id_col = next((c for c in profiles[0].keys() if c.lower() in {"id", "rst", "profile"}), None)
    for row in profiles:
        matches = 0
        compared = 0
        for locus, allele in exact.items():
            if locus not in row and locus.upper() not in row:
                continue
            compared += 1
            val = (row.get(locus) or row.get(locus.upper()) or "").strip()
            if val and val == allele:
                matches += 1
        if compared == 0:
            continue
        if matches > best_score:
            best_score = matches
            best_sp = normalize_species_name(row.get(species_col, "") if species_col else "")
            best_id = row.get(id_col, "") if id_col else ""
    support = (100.0 * best_score / max(1, len(exact))) if best_score >= 0 else 0.0
    return best_sp, support, best_id


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--assembly", required=True)
    p.add_argument("--db", required=True)
    p.add_argument("--blast-tsv", default="")
    p.add_argument("--threads", type=int, default=2)
    p.add_argument("--out-json", required=True)
    args = p.parse_args()

    out = Path(args.out_json)
    try:
        db = Path(args.db)
        if not db.exists():
            raise FileNotFoundError(f"rMLST database path does not exist: {db}")
        fastas = find_allele_fastas(db if db.is_dir() else db.parent)
        if db.is_file() and db.suffix.lower() in {".fa", ".fasta", ".fna", ".fas"}:
            fastas = [db]
        if not fastas and not args.blast_tsv:
            raise FileNotFoundError(
                f"No allele FASTA files found under {db}. Provide alleles.fasta or per-locus FASTA files."
            )

        if args.blast_tsv:
            blast_text = Path(args.blast_tsv).read_text(encoding="utf-8") if Path(args.blast_tsv).exists() else ""
        else:
            alleles = Path("rmlst_alleles.fasta")
            n_alleles = concat_alleles(fastas, alleles)
            if n_alleles == 0:
                raise RuntimeError("rMLST allele FASTA contained no sequences.")

            subprocess.run(
                ["makeblastdb", "-in", str(alleles), "-dbtype", "nucl", "-out", "rmlst_alleles"],
                check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
            )
            blast = subprocess.run(
                [
                    "blastn", "-task", "blastn", "-query", args.assembly, "-db", "rmlst_alleles",
                    "-num_threads", str(args.threads), "-max_target_seqs", "5",
                    "-outfmt", "6 qseqid sseqid pident length qlen slen evalue bitscore",
                ],
                check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
            )
            blast_text = blast.stdout

        best_by_locus: dict[str, dict] = {}
        for line in blast_text.splitlines():
            parts = line.split("\t")
            if len(parts) < 8:
                continue
            locus, allele = parse_locus_allele(parts[1])
            pident = float(parts[2])
            aln_len = int(parts[3])
            slen = int(parts[5])
            bitscore = float(parts[7])
            # Exact allele call: full-length 100% identity, matching PubMLST stage 1.
            exact = pident >= 99.999 and aln_len >= slen
            rec = {
                "locus": locus,
                "allele": allele,
                "pident": pident,
                "length": aln_len,
                "subject_length": slen,
                "bitscore": bitscore,
                "exact": exact,
            }
            prev = best_by_locus.get(locus)
            if prev is None or (exact and not prev["exact"]) or (rec["bitscore"] > prev["bitscore"] and exact == prev["exact"]):
                best_by_locus[locus] = rec

        exact_alleles = {loc: rec["allele"] for loc, rec in best_by_locus.items() if rec["exact"]}
        profiles = load_profiles(db / "profiles.tsv") if db.is_dir() else load_profiles(db.parent / "profiles.tsv")
        species, support, profile_id = call_species_from_profiles(exact_alleles, profiles)

        # Without a profiles table we can still report allele calls, but not a species.
        status = "ok" if species else "alleles_only"
        message = (
            f"Local rMLST called {len(exact_alleles)} exact allele(s) across {len(best_by_locus)} locus/loci."
        )
        if not profiles:
            message += " No profiles.tsv was found, so a species name could not be assigned from allele support."
        elif not species:
            message += " Profiles were present but no species reached a usable allele overlap."

        dump_json(out, {
            "status": status if species else "ok",
            "method": "local_blast_allele_call",
            "message": message,
            "species": species or None,
            "genus": extract_genus(species) if species else None,
            "support_pct": round(support, 2) if species else None,
            "profile_id": profile_id or None,
            "n_exact_alleles": len(exact_alleles),
            "n_loci_detected": len(best_by_locus),
            "exact_alleles": exact_alleles,
            "loci": list(best_by_locus.values()),
        })
        print(message)
        return 0
    except Exception as exc:
        dump_json(out, {
            "status": "error",
            "method": "local_blast_allele_call",
            "message": str(exc),
            "species": None,
            "genus": None,
            "support_pct": None,
        })
        print(f"rMLST local calling failed (ignored): {exc}", file=sys.stderr)
        return 0


if __name__ == "__main__":
    sys.exit(main())
