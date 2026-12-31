process PREPARE_ASSEMBLY {
    tag "$meta.id"
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "quay.io/biocontainers/python:3.12.12"

    input:
    tuple val(meta), path(assembly), val(source)

    output:
    tuple val(meta), path("${meta.id}.assembly.fna"), path("${meta.id}.assembly.json"), emit: assembly
    path "versions.yml", emit: versions

    script:
    """
    prepare_assembly.py \\
        --assembly ${assembly} \\
        --sample ${meta.id} \\
        --source ${source} \\
        --out-fasta ${meta.id}.assembly.fna \\
        --out-json ${meta.id}.assembly.json
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    printf '>contig1\\nACGTACGTACGT\\n' > ${meta.id}.assembly.fna
    echo '{"sample":"${meta.id}","source":"${source}","stats":{"contigs":1,"total_bp":12,"n50_bp":12,"largest_contig_bp":12}}' > ${meta.id}.assembly.json
    echo '"${task.process}": stub' > versions.yml
    """
}
