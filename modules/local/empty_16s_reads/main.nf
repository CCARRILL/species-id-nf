process EMPTY_16S_READS {
    tag "$meta.id"
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "quay.io/biocontainers/python:3.12.12"

    input:
    val meta

    output:
    tuple val(meta), path("${meta.id}.reads.blastn.tsv"), path("${meta.id}.reads.16s_seqs.json"), val("not_run_no_raw_reads"), val(-1), emit: reads

    script:
    """
    touch ${meta.id}.reads.blastn.tsv
    echo '{"recovered_sequences":[]}' > ${meta.id}.reads.16s_seqs.json
    """

    stub:
    """
    touch ${meta.id}.reads.blastn.tsv
    echo '{"recovered_sequences":[]}' > ${meta.id}.reads.16s_seqs.json
    """
}
