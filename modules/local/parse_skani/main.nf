process PARSE_SKANI {
    tag "$meta.id"
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "quay.io/biocontainers/python:3.12.12"

    input:
    tuple val(meta), path(skani_tsv), path(refs_json), path(skani_log)

    output:
    tuple val(meta), path("${meta.id}.ani.json"), emit: json
    path "versions.yml", emit: versions

    script:
    """
    parse_skani.py --skani-tsv ${skani_tsv} --refs-json ${refs_json} --skani-log ${skani_log} --out-json ${meta.id}.ani.json
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    echo '{"hits":[],"best_hit":null,"reference_genomes_tested":0}' > ${meta.id}.ani.json
    echo '"${task.process}": stub' > versions.yml
    """
}
