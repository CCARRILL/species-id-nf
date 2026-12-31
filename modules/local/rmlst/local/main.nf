process RMLST_LOCAL {
    tag "$meta.id"
    label 'process_single'
    label 'error_ignore'

    conda "conda-forge::python=3.12"
    container "quay.io/biocontainers/python:3.12.12"

    input:
    tuple val(meta), path(assembly), path(blast_tsv)
    path rmlst_db

    output:
    tuple val(meta), path("${meta.id}.rmlst.json"), emit: json, optional: true
    path "versions.yml", emit: versions, optional: true

    script:
    """
    rmlst_local.py --assembly ${assembly} --db ${rmlst_db} --blast-tsv ${blast_tsv} --out-json ${meta.id}.rmlst.json || true
    if [ ! -s ${meta.id}.rmlst.json ]; then
        echo '{"status":"error","message":"rMLST local calling produced no output","species":null}' > ${meta.id}.rmlst.json
    fi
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
