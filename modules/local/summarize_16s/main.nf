process SUMMARIZE_16S {
    tag "$meta.id"
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "quay.io/biocontainers/python:3.12.12"

    input:
    tuple val(meta), path(reads_blast), path(reads_seqs), path(asm_blast), path(asm_seqs), val(reads_method), val(recruited)

    output:
    tuple val(meta), path("${meta.id}.16s.json"), emit: json
    path "versions.yml", emit: versions

    script:
    def exclude_args = params.exclude_species ? params.exclude_species.toString().split(',').collect { "--exclude-species '${it.trim()}'" }.join(' ') : ''
    """
    summarize_16s.py \\
        --reads-blast ${reads_blast} \\
        --reads-seqs ${reads_seqs} \\
        --reads-method '${reads_method}' \\
        --recruited ${recruited} \\
        --asm-blast ${asm_blast} \\
        --asm-seqs ${asm_seqs} \\
        --max-candidates ${params.max_16s_candidates} \\
        ${exclude_args} \\
        --out-json ${meta.id}.16s.json
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    echo '{"primary_source":"none","primary_best_hit":null,"candidate_species":[],"from_reads":{"available":false},"from_assembly":{"available":true}}' > ${meta.id}.16s.json
    echo '"${task.process}": stub' > versions.yml
    """
}
