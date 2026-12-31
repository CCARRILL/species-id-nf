process FETCH_NCBI_GENOMES {
    tag "$meta.id"
    label 'process_low'

    conda "conda-forge::python=3.12"
    container "quay.io/biocontainers/python:3.12.12"

    input:
    tuple val(meta), path(mash_json), path(rrna_json)
    path local_refs

    output:
    tuple val(meta), path("refs/*.fna.gz"), path("refs.json"), path("refs.list"), emit: refs
    path "versions.yml", emit: versions

    script:
    def local_arg = params.local_reference_dir ? "--local-refs ${local_refs}" : ""
    def exclude_args = params.exclude_species ? params.exclude_species.toString().split(',').collect { token -> "--exclude-species '${token.trim()}'" }.join(' ') : ''
    def api_key = params.ncbi_api_key ?: ''
    def fail_args = params.simulate_download_failure ? "--simulate-download-failure ${params.simulate_download_failure}" : ''
    """
    mkdir -p refs cache
    fetch_ncbi_genomes.py \\
        --mash-json ${mash_json} \\
        --rrna-json ${rrna_json} \\
        --outdir refs \\
        --cache-dir cache \\
        ${local_arg} \\
        --max-per-species ${params.max_genomes_per_species} \\
        --max-genus-neighbors ${params.max_genus_neighbors} \\
        --ncbi-api-key '${api_key}' \\
        ${fail_args} \\
        ${exclude_args} \\
        --out-json refs.json \\
        --out-list refs.list
    # Guarantee a glob match even when no genomes were fetched.
    if ! ls refs/*.fna.gz >/dev/null 2>&1; then
        printf '' | gzip > refs/EMPTY.fna.gz
    fi
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p refs
    printf '' | gzip > refs/EMPTY.fna.gz
    echo '{"genomes":[],"queried_species":[]}' > refs.json
    touch refs.list
    echo '"${task.process}": stub' > versions.yml
    """
}
