#!/usr/bin/env python3
"""Build tiny CI fixtures: synthetic genomes, reads, reports, and 16S records."""

from __future__ import annotations

import gzip
import random
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TEST = ROOT / "assets" / "test"
ECOLI_16S = Path("/tmp/testdata/ecoli_16s.fna")


def read_fasta(path: Path) -> str:
    seq = []
    with path.open() as fh:
        for line in fh:
            if not line.startswith(">"):
                seq.append(line.strip())
    return "".join(seq).upper()


def write_fasta(path: Path, header: str, seq: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as fh:
        fh.write(f">{header}\n")
        for i in range(0, len(seq), 80):
            fh.write(seq[i : i + 80] + "\n")


def rand_dna(n: int, rng: random.Random) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def mutate(seq: str, rate: float, rng: random.Random) -> str:
    bases = "ACGT"
    out = []
    for b in seq:
        if rng.random() < rate:
            out.append(rng.choice([x for x in bases if x != b]))
        else:
            out.append(b)
    return "".join(out)


def write_fastq(path: Path, records: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        for name, seq in records:
            fh.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")


def simulate_pe(seq: str, rng: random.Random, n_pairs: int = 800, read_len: int = 150, insert: int = 300):
    r1, r2 = [], []
    max_start = len(seq) - insert
    for i in range(n_pairs):
        start = rng.randint(0, max_start)
        frag = seq[start : start + insert]
        left = frag[:read_len]
        right = frag[-read_len:]
        # reverse complement mate
        comp = str.maketrans("ACGT", "TGCA")
        right_rc = right.translate(comp)[::-1]
        r1.append((f"pair{i}/1", left))
        r2.append((f"pair{i}/2", right_rc))
    return r1, r2


def main() -> None:
    rng = random.Random(237)
    s16 = read_fasta(ECOLI_16S)
    # Two synthetic chromosomes: a match genome and a distant decoy.
    match_genome = rand_dna(25000, rng) + s16 + rand_dna(25000, rng)
    decoy_genome = rand_dna(52000, rng)
    distant_16s = mutate(s16, 0.25, rng)

    write_fasta(TEST / "assemblies" / "isolate_match.fna", "isolate_match", match_genome)
    write_fasta(TEST / "refs" / "GCF_900000001.1.fna", "GCF_900000001.1 Escherichia coli fixture", match_genome)
    write_fasta(TEST / "refs" / "GCF_900000002.1.fna", "GCF_900000002.1 Bacillus subtilis fixture", decoy_genome)
    write_fasta(TEST / "mash" / "GCF_900000001.1.fna", "GCF_900000001.1", match_genome)
    write_fasta(TEST / "mash" / "GCF_900000002.1.fna", "GCF_900000002.1", decoy_genome)

    r1, r2 = simulate_pe(match_genome, rng)
    write_fastq(TEST / "reads" / "isolate_match_R1.fastq.gz", r1)
    write_fastq(TEST / "reads" / "isolate_match_R2.fastq.gz", r2)
    write_fastq(TEST / "reads" / "isolate_reads_R1.fastq.gz", r1)
    write_fastq(TEST / "reads" / "isolate_reads_R2.fastq.gz", r2)

    (TEST / "16s").mkdir(parents=True, exist_ok=True)
    with (TEST / "16s" / "test_16s.fna").open("w") as fh:
        fh.write(">NR_024570.1 Escherichia coli strain U 5/41 16S ribosomal RNA, partial sequence\n")
        for i in range(0, len(s16), 80):
            fh.write(s16[i : i + 80] + "\n")
        fh.write(">NR_DECOY.1 Bacillus subtilis decoy 16S ribosomal RNA\n")
        for i in range(0, len(distant_16s), 80):
            fh.write(distant_16s[i : i + 80] + "\n")

    (TEST / "mash" / "assembly_report.txt").write_text(
        "Assembly_Accession\tOrganism_Name\tANI_Submitted_species\tANI_Best_ANI_match_Organism\t"
        "Assembly_Refseq_Category\tAssembly_Level\tANI_Comment\tCheckM_species_tax_id\n"
        "GCF_900000001.1\tEscherichia coli\tEscherichia coli\tEscherichia coli\treference\tcontig\ttype_strain\t562\n"
        "GCF_900000002.1\tBacillus subtilis\tBacillus subtilis\tBacillus subtilis\treference\tcontig\ttype_strain\t1423\n",
        encoding="utf-8",
    )
    (TEST / "refs" / "references.tsv").write_text(
        "accession\tfasta\tspecies\torganism_name\tis_type_strain\ttype_display\trefseq_category\tassembly_level\n"
        "GCF_900000001.1\tGCF_900000001.1.fna\tEscherichia coli\tEscherichia coli\ttrue\ttype strain of Escherichia coli\treference\tcontig\n"
        "GCF_900000002.1\tGCF_900000002.1.fna\tBacillus subtilis\tBacillus subtilis\ttrue\ttype strain of Bacillus subtilis\treference\tcontig\n",
        encoding="utf-8",
    )
    (TEST / "samplesheet_test.csv").write_text(
        "sample,fastq_1,fastq_2,assembly\n"
        f"isolate_asm,,,{TEST / 'assemblies' / 'isolate_match.fna'}\n"
        f"isolate_both,{TEST / 'reads' / 'isolate_match_R1.fastq.gz'},{TEST / 'reads' / 'isolate_match_R2.fastq.gz'},{TEST / 'assemblies' / 'isolate_match.fna'}\n"
        f"isolate_reads,{TEST / 'reads' / 'isolate_reads_R1.fastq.gz'},{TEST / 'reads' / 'isolate_reads_R2.fastq.gz'},\n",
        encoding="utf-8",
    )
    print("Wrote test fixtures under", TEST)


if __name__ == "__main__":
    main()
