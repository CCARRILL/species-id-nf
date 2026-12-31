process MASH_SKETCH {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::mash=2.3"
    container "quay.io/biocontainers/mash:2.3--hf85e966_11"

    input:
    tuple val(meta), path(assembly)

    output:
    tuple val(meta), path("${meta.id}.query.msh"), emit: sketch
    path "versions.yml", emit: versions

    script:
    // Sketch the query first so mash dist can stream the large reference DB.
    """
    mash sketch -k 21 -s 1000 -o ${meta.id}.query ${assembly}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mash: \$(mash --version)
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.query.msh
    echo '"${task.process}": stub' > versions.yml
    """
}
