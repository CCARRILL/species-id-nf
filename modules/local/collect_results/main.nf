process COLLECT_RESULTS {
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "quay.io/biocontainers/python:3.12.12"

    input:
    path summaries

    output:
    path "species_id_summary.tsv", emit: tsv
    path "versions.yml", emit: versions

    script:
    """
    collect_results.py --tsv ${summaries} --out species_id_summary.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    printf 'sample\\tverdict\\n' > species_id_summary.tsv
    echo '"${task.process}": stub' > versions.yml
    """
}
