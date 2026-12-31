/*
 * Main species identification workflow.
 *
 * Evidence model (TYGS-inspired):
 *   1. Mash screen against FRDR RefSeq v237 — fast neighbourhood, not the final call
 *   2. 16S from raw reads plus assembly cross-check — genus corroboration / contamination
 *   3. skani ANI against NCBI type/reference genomes — primary species decider
 *   4. Optional rMLST — extra line of evidence, never required for a verdict
 */

include { VALIDATE_SAMPLESHEET } from '../modules/local/validate_samplesheet/main'
include { MEGAHIT_ASSEMBLY     } from '../modules/local/megahit/main'
include { PREPARE_ASSEMBLY     } from '../modules/local/prepare_assembly/main'
include { MASH_SKETCH          } from '../modules/local/mash/sketch/main'
include { MASH_DIST            } from '../modules/local/mash/dist/main'
include { PARSE_MASH           } from '../modules/local/parse_mash/main'
include { MAKEBLASTDB_16S      } from '../modules/local/blast/makeblastdb/main'
include { MINIMAP2_16S         } from '../modules/local/minimap2/align_16s/main'
include { SAMTOOLS_RECRUIT_16S } from '../modules/local/samtools/recruit_16s/main'
include { SPADES_ISOLATE_16S   } from '../modules/local/spades/isolate_16s/main'
include { MEGAHIT_16S_FALLBACK } from '../modules/local/megahit/fallback_16s/main'
include { BARRNAP as BARRNAP_READS } from '../modules/local/barrnap/main'
include { BARRNAP as BARRNAP_ASM   } from '../modules/local/barrnap/main'
include { FILTER_16S as FILTER_16S_READS } from '../modules/local/filter_16s/main'
include { FILTER_16S as FILTER_16S_ASM   } from '../modules/local/filter_16s/main'
include { BLASTN_16S as BLASTN_16S_READS } from '../modules/local/blast/blastn_16s/main'
include { BLASTN_16S as BLASTN_16S_ASM   } from '../modules/local/blast/blastn_16s/main'
include { EMPTY_16S_READS      } from '../modules/local/empty_16s_reads/main'
include { SUMMARIZE_16S        } from '../modules/local/summarize_16s/main'
include { FETCH_NCBI_GENOMES   } from '../modules/local/fetch_ncbi/main'
include { SKANI_DIST           } from '../modules/local/skani/dist/main'
include { PARSE_SKANI          } from '../modules/local/parse_skani/main'
include { RMLST_BLAST          } from '../modules/local/rmlst/blast/main'
include { RMLST_LOCAL          } from '../modules/local/rmlst/local/main'
include { RMLST_API            } from '../modules/local/rmlst/api/main'
include { RMLST_SKIP           } from '../modules/local/rmlst/skip/main'
include { RECONCILE_REPORT     } from '../modules/local/reconcile_report/main'
include { COLLECT_RESULTS      } from '../modules/local/collect_results/main'

workflow SPECIES_ID {
    if (!params.input) {
        error "Please provide --input samplesheet.csv"
    }
    if (!file(params.mash_db).exists()) {
        error "Mash database not found: ${params.mash_db}. Run bin/setup_databases.sh or pass --mash_db to an existing local copy of RefSeq_bacteria_v237.msh."
    }
    if (file(params.mash_db).size() < 1000) {
        error "Mash database looks truncated or empty: ${params.mash_db}. A partial sketch must not be used."
    }
    if (!file(params.assembly_report).exists()) {
        error "Assembly report not found: ${params.assembly_report}."
    }
    if (file(params.assembly_report).size() < 20) {
        error "Assembly report looks empty or truncated: ${params.assembly_report}."
    }
    if (!file(params.rrna16s_fasta).exists()) {
        error "16S FASTA not found: ${params.rrna16s_fasta}. Run bin/setup_databases.sh or pass --rrna16s_fasta."
    }
    if (file(params.rrna16s_fasta).size() < 50) {
        error "16S FASTA looks empty or truncated: ${params.rrna16s_fasta}."
    }

    VALIDATE_SAMPLESHEET(file(params.input))

    ch_samples = VALIDATE_SAMPLESHEET.out.csv
        .splitCsv(header: true)
        .map { row ->
            def meta = [
                id: row.sample,
                has_reads: row.fastq_1 ? true : false,
                has_assembly: row.assembly ? true : false
            ]
            def reads = row.fastq_1 ? [file(row.fastq_1), file(row.fastq_2)] : []
            def assembly = row.assembly ? file(row.assembly) : []
            tuple(meta, reads, assembly)
        }

    ch_need_asm = ch_samples.filter { meta, reads, assembly -> !meta.has_assembly }
        .map { meta, reads, assembly -> tuple(meta, reads) }
    ch_have_asm = ch_samples.filter { meta, reads, assembly -> meta.has_assembly }
        .map { meta, reads, assembly -> tuple(meta, assembly, 'user_provided') }

    MEGAHIT_ASSEMBLY(ch_need_asm)
    ch_megahit_prep = MEGAHIT_ASSEMBLY.out.assembly
        .map { meta, fasta -> tuple(meta, fasta, 'megahit_from_reads') }

    PREPARE_ASSEMBLY(ch_have_asm.mix(ch_megahit_prep))
    ch_assembly = PREPARE_ASSEMBLY.out.assembly.map { meta, fasta, json -> tuple(meta, fasta) }
    ch_assembly_json = PREPARE_ASSEMBLY.out.assembly.map { meta, fasta, json -> tuple(meta, json) }

    // Stage 1: Mash. Query is sketched first so dist streams the reference DB.
    MASH_SKETCH(ch_assembly)
    MASH_DIST(MASH_SKETCH.out.sketch, file(params.mash_db))
    PARSE_MASH(MASH_DIST.out.dist, file(params.assembly_report))

    // Stage 2: 16S
    MAKEBLASTDB_16S(file(params.rrna16s_fasta))
    ch_blastdb = MAKEBLASTDB_16S.out.db.collect()
    ch_dbprefix = MAKEBLASTDB_16S.out.prefix

    ch_with_reads = ch_samples.filter { meta, reads, assembly -> meta.has_reads }
        .map { meta, reads, assembly -> tuple(meta, reads) }
    ch_no_reads = ch_samples.filter { meta, reads, assembly -> !meta.has_reads }
        .map { meta, reads, assembly -> meta }

    MINIMAP2_16S(ch_with_reads, file(params.rrna16s_fasta))
    SAMTOOLS_RECRUIT_16S(MINIMAP2_16S.out.sam)
    ch_recruited = SAMTOOLS_RECRUIT_16S.out.reads
        .map { meta, r1, r2, count -> tuple(meta, r1, r2) }
    SPADES_ISOLATE_16S(ch_recruited)
    ch_spades_in = SPADES_ISOLATE_16S.out.contigs
        .join(ch_recruited)
        .map { meta, contigs, r1, r2 -> tuple(meta, r1, r2, contigs) }
    MEGAHIT_16S_FALLBACK(ch_spades_in)

    BARRNAP_READS(MEGAHIT_16S_FALLBACK.out.contigs.map { meta, fa -> tuple(meta, fa, 'reads') })
    FILTER_16S_READS(BARRNAP_READS.out.rrna)
    BLASTN_16S_READS(
        FILTER_16S_READS.out.seqs.map { meta, fna, json, label -> tuple(meta, fna, 'reads') },
        ch_blastdb,
        ch_dbprefix
    )

    BARRNAP_ASM(ch_assembly.map { meta, fa -> tuple(meta, fa, 'assembly') })
    FILTER_16S_ASM(BARRNAP_ASM.out.rrna)
    BLASTN_16S_ASM(
        FILTER_16S_ASM.out.seqs.map { meta, fna, json, label -> tuple(meta, fna, 'assembly') },
        ch_blastdb,
        ch_dbprefix
    )

    EMPTY_16S_READS(ch_no_reads)

    ch_reads_16s = BLASTN_16S_READS.out.hits
        .map { meta, blast, label -> tuple(meta, blast) }
        .join(FILTER_16S_READS.out.seqs.map { meta, fna, json, label -> tuple(meta, json) })
        .join(SAMTOOLS_RECRUIT_16S.out.reads.map { meta, r1, r2, count -> tuple(meta, count) })
        .map { meta, blast, json, count ->
            tuple(meta, blast, json, 'minimap2_recruit -> spades/megahit -> barrnap -> blastn', count.text.trim())
        }
        .mix(EMPTY_16S_READS.out.reads)

    ch_asm_16s = BLASTN_16S_ASM.out.hits
        .map { meta, blast, label -> tuple(meta, blast) }
        .join(FILTER_16S_ASM.out.seqs.map { meta, fna, json, label -> tuple(meta, json) })

    ch_16s_in = ch_reads_16s.join(ch_asm_16s)
        .map { meta, rblast, rjson, method, recruited, ablast, ajson ->
            tuple(meta, rblast, rjson, ablast, ajson, method, recruited)
        }
    SUMMARIZE_16S(ch_16s_in)

    // Stage 3: ANI against type/reference genomes
    ch_local_refs = params.local_reference_dir ? file(params.local_reference_dir) : file("${projectDir}/assets")
    FETCH_NCBI_GENOMES(
        PARSE_MASH.out.json.join(SUMMARIZE_16S.out.json),
        ch_local_refs
    )
    ch_skani_in = ch_assembly
        .join(FETCH_NCBI_GENOMES.out.refs)
        .map { meta, fasta, refs, refs_json, refs_list -> tuple(meta, fasta, refs, refs_json, refs_list) }
    SKANI_DIST(ch_skani_in)
    PARSE_SKANI(SKANI_DIST.out.dist)

    // Optional rMLST. Always emit a JSON record so reconciliation never blocks.
    // Failures in the optional stage are ignored and replaced with a skip/error note.
    ch_rmlst_meta = ch_assembly.map { meta, fasta -> meta }
    def rmlst_reason = 'not_run'
    if (params.run_rmlst && !params.rmlst_db && !params.rmlst_use_api) {
        rmlst_reason = 'not_configured'
        log.warn """
        rMLST was requested (--run_rmlst) but neither --rmlst_db nor --rmlst_use_api was set.
        The rMLST database cannot be packaged or redistributed. Register at https://pubmlst.org/,
        accept the rMLST licence, download your own copy, and pass --rmlst_db.
        Continuing without rMLST.
        """.stripIndent()
    }
    RMLST_SKIP(ch_rmlst_meta.map { meta -> tuple(meta, rmlst_reason) })
    ch_rmlst_final = RMLST_SKIP.out.json

    if (params.run_rmlst && params.rmlst_db) {
        RMLST_BLAST(ch_assembly, file(params.rmlst_db))
        RMLST_LOCAL(
            ch_assembly.join(RMLST_BLAST.out.hits),
            file(params.rmlst_db)
        )
        ch_rmlst_final = RMLST_SKIP.out.json
            .join(RMLST_LOCAL.out.json, remainder: true)
            .map { meta, skip_json, local_json -> tuple(meta, local_json ?: skip_json) }
    } else if (params.run_rmlst && params.rmlst_use_api) {
        RMLST_API(ch_assembly)
        ch_rmlst_final = RMLST_SKIP.out.json
            .join(RMLST_API.out.json, remainder: true)
            .map { meta, skip_json, api_json -> tuple(meta, api_json ?: skip_json) }
    }

    // Thresholds file for the report
    def th = [
        ani_species_pct: params.ani_species_pct,
        ani_borderline_low_pct: params.ani_borderline_low_pct,
        ani_min_aligned_fraction_pct: params.ani_min_aligned_fraction_pct,
        ani_multi_species_margin_pct: params.ani_multi_species_margin_pct,
        mash_species_distance: params.mash_species_distance,
        mash_borderline_distance: params.mash_borderline_distance,
        mash_max_distance_screen: params.mash_max_distance_screen,
        rrna16s_species_pct: params.rrna16s_species_pct,
        rrna16s_genus_pct: params.rrna16s_genus_pct,
        rrna16s_min_length_bp: params.rrna16s_min_length_bp,
        ani_min_successful_comparisons: params.ani_min_successful_comparisons
    ]
    def th_file = file("${workflow.launchDir}/.species_id_thresholds.json")
    th_file.text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(th))

    ch_reads_flag = ch_samples.map { meta, reads, assembly -> tuple(meta, meta.has_reads) }

    ch_reconcile = ch_assembly_json
        .join(PARSE_MASH.out.json)
        .join(SUMMARIZE_16S.out.json)
        .join(PARSE_SKANI.out.json)
        .join(ch_rmlst_final, remainder: true)
        .map { meta, asm, mash, rrna, ani, rmlst ->
            tuple(meta, asm, mash, rrna, ani, rmlst)
        }
        .join(ch_reads_flag)
        .map { meta, asm, mash, rrna, ani, rmlst, reads_provided ->
            // If optional rMLST produced no JSON, write is handled by remainder null.
            tuple(meta, asm, mash, rrna, ani, rmlst ?: file("${projectDir}/assets/rmlst_missing.json"), reads_provided)
        }

    RECONCILE_REPORT(ch_reconcile, th_file)
    COLLECT_RESULTS(RECONCILE_REPORT.out.report.map { meta, tsv, report, json -> tsv }.collect())
}
