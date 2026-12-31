/*
 * Mash screen subworkflow.
 * The query assembly is sketched first and passed as the FIRST argument to
 * mash dist so the 4.46 GB FRDR database is streamed from disk.
 */

include { MASH_SKETCH } from '../../modules/local/mash/sketch/main'
include { MASH_DIST   } from '../../modules/local/mash/dist/main'
include { PARSE_MASH  } from '../../modules/local/parse_mash/main'

workflow MASH_SCREEN {
    take:
    ch_assembly      // tuple(meta, fasta)
    mash_db
    assembly_report

    main:
    MASH_SKETCH(ch_assembly)
    MASH_DIST(MASH_SKETCH.out.sketch, mash_db)
    PARSE_MASH(MASH_DIST.out.dist, assembly_report)

    emit:
    json = PARSE_MASH.out.json
    dist = MASH_DIST.out.dist
}
