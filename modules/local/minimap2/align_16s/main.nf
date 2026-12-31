process MINIMAP2_16S {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::minimap2=2.28"
    container "quay.io/biocontainers/minimap2:2.28--h577a1d6_4"

    input:
    tuple val(meta), path(reads)
    path rrna_fasta

    output:
    tuple val(meta), path("${meta.id}.16s.sam"), emit: sam
    path "versions.yml", emit: versions

    script:
    """
    minimap2 -ax sr -t ${task.cpus} --secondary=no ${rrna_fasta} ${reads[0]} ${reads[1]} > ${meta.id}.16s.sam
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2: \$(minimap2 --version)
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.16s.sam
    echo '"${task.process}": stub' > versions.yml
    """
}
