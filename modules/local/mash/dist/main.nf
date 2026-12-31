process MASH_DIST {
    tag "$meta.id"
    label 'process_mash'

    conda "bioconda::mash=2.3"
    container "quay.io/biocontainers/mash:2.3--hf85e966_11"

    input:
    tuple val(meta), path(query_sketch)
    path mash_db

    output:
    tuple val(meta), path("${meta.id}.mash_dist.tsv"), emit: dist
    path "versions.yml", emit: versions

    script:
    // Query sketch FIRST: Mash holds ~16 KB in RAM and streams the 4.46 GB DB from disk.
    // Passing the DB first would load the entire sketch collection into memory.
    """
    mash dist -p ${task.cpus} -d ${params.mash_max_distance_screen} ${query_sketch} ${mash_db} > ${meta.id}.mash_dist.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mash: \$(mash --version)
    END_VERSIONS
    """

    stub:
    """
    printf 'query\\tGCF_000000001.1\\t0.001\\t0\\t900/1000\\n' > ${meta.id}.mash_dist.tsv
    echo '"${task.process}": stub' > versions.yml
    """
}
