#!/usr/bin/env nextflow
/*
 * species-id-nf
 * TYGS-inspired bacterial species identification from raw Illumina PE reads
 * and/or a genome assembly.
 */

nextflow.enable.dsl = 2

include { SPECIES_ID } from './workflows/species_id'

workflow {
    if (params.help) {
        log.info """
        species-id-nf ${workflow.manifest.version}

        Usage:
          nextflow run . -profile docker --input samplesheet.csv --outdir ./results \\
            --mash_db /path/to/RefSeq_bacteria_v237.msh \\
            --assembly_report /path/to/assembly_report.txt \\
            --rrna16s_fasta /path/to/bacteria.16SrRNA.fna

        Samplesheet columns: sample,fastq_1,fastq_2,assembly
        Reads and/or assembly may be omitted per row, but not both.

        Optional rMLST (off by default):
          --run_rmlst --rmlst_db /path/to/your/registered/rmlst_db
          --run_rmlst --rmlst_use_api

        See README.md for database setup, thresholds, and citations.
        """.stripIndent()
        exit 0
    }
    SPECIES_ID()
}
