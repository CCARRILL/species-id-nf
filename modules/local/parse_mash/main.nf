process PARSE_MASH {
    tag "$meta.id"
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "quay.io/biocontainers/python:3.12.12"

    input:
    tuple val(meta), path(mash_tsv)
    path assembly_report

    output:
    tuple val(meta), path("${meta.id}.mash.json"), emit: json
    path "versions.yml", emit: versions

    script:
    def exclude_args = params.exclude_species ? params.exclude_species.toString().split(',').collect { "--exclude-species '${it.trim()}'" }.join(' ') : ''
    """
    parse_mash.py \\
        --mash-tsv ${mash_tsv} \\
        --assembly-report ${assembly_report} \\
        --max-candidates ${params.max_mash_candidates} \\
        ${exclude_args} \\
        --out-json ${meta.id}.mash.json
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    echo '{"candidate_species":[],"best_hit":null,"species_summary":[],"top_hits":[]}' > ${meta.id}.mash.json
    echo '"${task.process}": stub' > versions.yml
    """
}
