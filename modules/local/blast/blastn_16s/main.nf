process BLASTN_16S {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::blast=2.16.0"
    container "quay.io/biocontainers/blast:2.16.0--h66d330f_5"

    input:
    tuple val(meta), path(query), val(label)
    path blastdb
    val db_prefix

    output:
    tuple val(meta), path("${meta.id}.${label}.blastn.tsv"), val(label), emit: hits
    path "versions.yml", emit: versions

    script:
    """
    if [ -s ${query} ]; then
        blastn -task blastn -query ${query} -db ${db_prefix} -num_threads ${task.cpus} \\
            -max_target_seqs 25 \\
            -outfmt "6 qseqid sseqid pident length qlen slen qcovs evalue bitscore stitle" \\
            > ${meta.id}.${label}.blastn.tsv
    else
        touch ${meta.id}.${label}.blastn.tsv
    fi
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        blast: \$(blastn -version | head -n1 | sed 's/blastn: //')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.${label}.blastn.tsv
    echo '"${task.process}": stub' > versions.yml
    """
}
