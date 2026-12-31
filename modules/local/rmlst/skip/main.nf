process RMLST_SKIP {
    tag "$meta.id"
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "quay.io/biocontainers/python:3.12.12"

    input:
    tuple val(meta), val(reason)

    output:
    tuple val(meta), path("${meta.id}.rmlst.json"), emit: json
    path "versions.yml", emit: versions

    script:
    """
    rmlst_skip.py --out-json ${meta.id}.rmlst.json --reason '${reason}'
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    echo '{"status":"skipped","message":"stub","species":null}' > ${meta.id}.rmlst.json
    echo '"${task.process}": stub' > versions.yml
    """
}
