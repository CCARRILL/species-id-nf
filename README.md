# species-id-nf

A Nextflow DSL2 pipeline for bacterial species identification from raw Illumina paired-end reads and/or a genome assembly. It follows the spirit of the Type Strain Genome Server (TYGS) by combining independent lines of evidence and returning either a confirmed species, an ambiguous call that needs manual review, or a flag that the isolate is likely a novel species.

This repository is an nf-core-style rewrite of a validated local Python workflow. The scientific rules, tool invocations, and thresholds are ported from that reference rather than reinvented.

## Evidence model

| Stage | Method | Role |
|---|---|---|
| 1. Mash screen | `mash dist` against the FRDR RefSeq Bacterial Mash Database v237 (539,248 genomes, k=21, s=1000) | Fast neighbourhood and candidate species. Not the final call. |
| 2. 16S rRNA | Recruit reads with `minimap2 -ax sr`, extract pairs with `samtools`, assemble with SPAdes `--isolate` (MEGAHIT fallback), call coordinates with `barrnap`, identify with `blastn`. Assembly `barrnap` + `blastn` is an independent cross-check. | Genus corroboration and contamination signal. Never decides a species alone. |
| 3. Whole-genome ANI | `skani` against NCBI Datasets v2 type-strain genomes (`filters.from_type=true`), then RefSeq reference assemblies | Primary species-level decider. |
| 4. rMLST (optional, off) | Local allele calling against a **user-supplied** rMLST database, or the PubMLST species-ID REST API | Extra evidence, reported alongside the others and flagged on disagreement. |

A final reconciliation step emits `confirmed <species>`, `ambiguous / check manually`, or `likely novel species`.

## Quick start

```bash
# 1. Fetch public databases (16S automatically; Mash is 4.46 GB and optional to download)
bash bin/setup_databases.sh ./databases
# To also download the Mash sketch:
# DOWNLOAD_MASH=1 bash bin/setup_databases.sh ./databases

# 2. Write a samplesheet
# sample,fastq_1,fastq_2,assembly
# isolate_01,reads/isolate_01_R1.fastq.gz,reads/isolate_01_R2.fastq.gz,assemblies/isolate_01.fna
# isolate_02,reads/isolate_02_R1.fastq.gz,reads/isolate_02_R2.fastq.gz,
# isolate_03,,,assemblies/isolate_03.fna

# 3. Run
nextflow run . -profile docker \
  --input samplesheet.csv \
  --mash_db ./databases/mash/RefSeq_bacteria_v237.msh \
  --assembly_report ./databases/mash/assembly_report.txt \
  --rrna16s_fasta ./databases/16s/bacteria.16SrRNA.fna \
  --outdir ./results
```

If you already have the FRDR sketch and 16S FASTA, point the same parameters at those local copies. The pipeline never vendors the 4.46 GB Mash database.

Profiles: `docker`, `singularity`, `conda`, and `test`. Combine with a comma, for example `-profile test,docker`.

## Samplesheet

CSV with header `sample,fastq_1,fastq_2,assembly`. Reads or assembly may be omitted per row, but not both. The samplesheet is validated at launch.

| Mode | What the pipeline does |
|---|---|
| Reads + assembly | Uses the supplied assembly for Mash/ANI; recovers 16S from reads and cross-checks the assembly |
| Reads only | Builds a MEGAHIT draft assembly (`--min-contig-len 500`) and recovers 16S from reads |
| Assembly only | Uses assembly `barrnap` for 16S |

## Database setup

### FRDR Mash sketch

Cooper, Carrillo & Koziol 2026, doi:[10.20383/103.01916](https://doi.org/10.20383/103.01916)

- Landing page: https://www.frdr-dfdr.ca/repo/dataset/0b33a364-0abe-4d2d-bdf2-4f2857b88ced
- Files: `RefSeq_bacteria_v237.msh` and `assembly_report.txt`

**Memory-safe Mash invocation (preserved from the reference implementation):** sketch the query first, then pass the query sketch as the **first** argument:

```bash
mash sketch -k 21 -s 1000 -o query_sketch assembly.fna
mash dist -p 4 -d 0.25 query_sketch.msh RefSeq_bacteria_v237.msh
```

Mash then holds ~16 KB in RAM and streams the 4.46 GB database from disk. Passing the database first would load it into memory.

### NCBI 16S Targeted Loci

https://ftp.ncbi.nlm.nih.gov/refseq/TargetedLoci/Bacteria/bacteria.16SrRNA.fna.gz

`bin/setup_databases.sh` downloads and, if `makeblastdb` is available, indexes this FASTA. The pipeline can also build the BLAST index on first run.

### NCBI type-strain genomes

Stage 3 queries the NCBI Datasets v2 API:

1. `filters.assembly_source=refseq&filters.from_type=true`
2. `filters.reference_only=true`
3. GenBank type strains as fallback
4. Congeneric type strains when few candidates are available

Downloaded genomes are cached under `--genome_cache_dir`. The `test` profile uses local fixture genomes and does not call NCBI.

## Optional rMLST

rMLST indexes the 53 ribosomal protein subunit loci and is a strong species-level scheme. It is **off by default** (`--run_rmlst`).

### Why the database is not packaged

The rMLST allele database is licensed by Oxford University Innovation. Users must register with PubMLST, accept the rMLST terms, and obtain their own copy. The licence prohibits redistribution. This pipeline therefore:

- never vendors or auto-downloads the rMLST database
- takes the database location as `--rmlst_db`
- takes API credentials, if used, from `--rmlst_api_token` or the `RMLST_API_TOKEN` environment variable / Nextflow secret
- skips cleanly with a message pointing at https://pubmlst.org/ when `--run_rmlst` is set but nothing is configured
- never lets an rMLST failure fail the whole run

This matches how the owner's lab already treats rMLST in ConFindr: the user registers, downloads their own copy, and points the tool at that path.

### Choice of implementation

Two routes were considered:

1. **PubMLST REST API** (`POST https://rest.pubmlst.org/db/pubmlst_rmlst_seqdef_kiosk/schemes/1/sequence`). Convenient, and it returns the official species prediction. It uploads the assembly to PubMLST, depends on the network, and is subject to PubMLST rate limits. It is available as an explicit opt-in: `--run_rmlst --rmlst_use_api`.
2. **Local allele calling** against a user-supplied database. BLASTN records exact allele matches; if the user also supplies `profiles.tsv` with species columns, the pipeline reports the species with the highest allele support. PubMLST treats >90% allele support for a single species node as high confidence.

**Default when rMLST is enabled:** local calling with `--rmlst_db`, because unpublished isolate genomes often cannot leave the local environment and because the lab already manages a registered local copy for ConFindr. The API remains available when a local database is not at hand and upload is acceptable.

Expected local layout:

```text
rmlst_db/
  alleles.fasta          # or per-locus *.fasta / *.fas / *.tfa files
  profiles.tsv           # optional: species plus BACT* allele columns
```

```bash
nextflow run . -profile docker --input samplesheet.csv --run_rmlst --rmlst_db /path/to/your/rmlst_db ...
```

## Thresholds

These values are configurable in `nextflow.config`.

| Evidence | Threshold | Interpretation |
|---|---|---|
| ANI (`skani`) | `>= 95.0%` and aligned fraction `>= 50%` | Same species (primary decider) |
| ANI (`skani`) | `94.0–95.0%`, or AF `< 50%` | Borderline / ambiguous |
| ANI (`skani`) | `< 94.0%` to all tested type/reference genomes | Candidate novel species |
| Mash distance | `<= 0.05` (borderline `<= 0.07`) | Consistent with same species (`D ≈ 1 − ANI/100`) |
| 16S rRNA | `>= 98.7%` species screen, `>= 94.5%` genus | Corroborating only |

Scientific rationale:

- The 95% ANI boundary is the operational replacement for 70% DNA–DNA hybridisation (Goris et al. 2007; Richter & Rosselló-Móra 2009; Jain et al. 2018). Riesco & Trujillo 2024 retain this genome-based standard.
- The 94–95% window is a real transition zone, not a hard cliff, so those calls are `ambiguous / check manually`.
- Aligned fraction matters: a high ANI over a small shared fraction can be a plasmid, a conserved island, or contamination rather than a whole-genome species match.
- Mash distance tracks ANI closely enough for a screen (Ondov et al. 2016) but is not used to confirm a species.
- 16S 98.7% / 94.5% follow Kim et al. 2014 and Yarza et al. 2014. Chun et al. 2018 still treat 16S as insufficient on its own for species descriptions.

### Verdict rules

- **`confirmed <species>`**: best valid ANI `>= 95%` (AF `>= 50%`) to a single clear species, Mash agrees or supports that species within `D <= 0.05`, and 16S does not contradict at genus level.
- **`likely novel species`**: all tested type/reference genomes have ANI `< 94%`, Mash does not find a named RefSeq species within `D <= 0.05`, **and** every selected reference genome was successfully downloaded and compared. A failed download or comparison makes this verdict unreachable.
- **`ambiguous / check manually`**: borderline ANI, low aligned fraction, two species both `>= 95%` ANI within 0.5%, a genus-level conflict among Mash, ANI, 16S, or rMLST, or an incomplete ANI reference set.

## Outputs

Per sample, under `results/<sample>/`:

- `<sample>_report.txt` — human-readable report
- `<sample>_summary.tsv` — one-row summary, including `tygs_followup` and `tygs_reason`
- `<sample>_results.json` — full structured evidence

## TYGS follow-up

Any result that is not a clean, high-confidence confirmation tells the user to follow up with TYGS ([https://tygs.dsmz.de/](https://tygs.dsmz.de/)) and gives a short reason, for example `ANI 94.5% is in the borderline zone` or `reference retrieval failed: rerun first, then TYGS if still unresolved`. A clean confirmation gets no TYGS message. This is advisory only: thresholds and verdicts are unchanged. See [docs/tygs.md](docs/tygs.md).

Combined:

- `results/species_id_summary.tsv` — all samples

## Test profile

```bash
nextflow run . -profile test,docker --outdir ./results
```

The test profile uses tiny local fixtures (synthetic genomes, subsampled reads, a two-genome Mash sketch, and a two-record 16S database). It does not download the 4.46 GB FRDR sketch or call NCBI. The same Mash / 16S / ANI / reconciliation path runs.

## Limitations

1. **16S cannot resolve sister species** in genera such as *Bacillus* and *Pseudomonas*. Shared 16S identity of 99–100% with whole-genome ANI below 94% is well documented. 16S is corroborating evidence and a contamination check only.
2. **RefSeq organism labels lag taxonomic revisions.** Mash hits inherit those labels. KT2440 is still widely labelled *Pseudomonas putida* despite reclassification to *P. alloputida*. Anchoring ANI on NCBI type-strain genomes reduces this problem but does not eliminate it.
3. **Some species complexes ignore a strict 95% ANI boundary** (*E. coli*/*Shigella*, *Bacillus cereus* group, *Brucella*). Multi-species `>= 95%` overlaps are flagged as ambiguous.
4. **A `likely novel species` call is a screen.** Formal description still needs dDDH confirmation on TYGS (dDDH `< 70%`, formula *d4*; Meier-Kolthoff & Göker 2019) and LPSN nomenclature checks.
5. **Stage 3 needs network access** the first time a candidate species is seen, unless genomes are already cached or `--local_reference_dir` is set. NCBI Datasets requests are retried with exponential backoff and jitter, and are rate-limited to about 3 requests/second without a key or 10 with `--ncbi_api_key` / `NCBI_API_KEY`.
6. **Incomplete reference evidence is not novelty.** A failed NCBI candidate search, a failed genome download, or a reference that `skani` silently skipped are all missing comparisons, not below-threshold comparisons. Any of these blocks `likely novel species` and yields `ambiguous / check manually`. The report and the `reference_download_failures`, `reference_query_failures`, and `reference_comparison_failures` TSV columns name what was missing. An ambiguous-due-to-failed-downloads result means the isolate may still be a known species whose type genome was not retrieved or compared. Rerun when NCBI is reachable, or supply the missing genomes locally. Cached genomes are checked to ensure they decompress and parse as FASTA before use. A successful NCBI search that returns no assemblies is recorded as an empty result, not as a failure. At least one successful ANI comparison is required before a confirmed or novel verdict is issued. A missing or truncated Mash sketch, assembly report, or 16S FASTA fails the run at launch rather than being treated as "no hits".
7. **rMLST is optional and licence-restricted.** Without a user-supplied database or API opt-in, the pipeline proceeds on Mash, 16S, and ANI alone.

## Reference validation (Python implementation)

The source workflow was tested on public Illumina WGS runs:

| Case | Result |
|---|---|
| *Bacillus subtilis* 168 (`DRR008455`) | `confirmed Bacillus subtilis` |
| *P. putida* KT2440 (`ERR1554539`) | `confirmed Pseudomonas alloputida` — ANI recovered the current species despite the legacy RefSeq label |
| Contaminated *B. subtilis* run (`DRR460837`) | `ambiguous / check manually` — mixed *B. subtilis* and *S. lugdunensis* |
| Leave-species-out *B. subtilis* | `likely novel species` |

## Citations

See [CITATIONS.md](CITATIONS.md).

## License

MIT. See [LICENSE](LICENSE). rMLST data remain under the PubMLST / Oxford licence and are not covered by this MIT grant.
