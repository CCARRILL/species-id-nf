process FILTER_16S {
    tag "$meta.id"
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "quay.io/biocontainers/python:3.12.12"

    input:
    tuple val(meta), path(gff), path(raw_fna), val(label)

    output:
    tuple val(meta), path("${meta.id}_16s_from_${label}.fna"), path("${meta.id}.${label}.16s_seqs.json"), val(label), emit: seqs
    path "versions.yml", emit: versions

    script:
    """
    filter_barrnap_16s.py \\
        --gff ${gff} \\
        --raw-fna ${raw_fna} \\
        --out-fna ${meta.id}_16s_from_${label}.fna \\
        --out-json ${meta.id}.${label}.16s_seqs.json \\
        --min-len ${params.rrna16s_min_length_bp}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}_16s_from_${label}.fna
    echo '{"recovered_sequences":[]}' > ${meta.id}.${label}.16s_seqs.json
    echo '"${task.process}": stub' > versions.yml
    """
}
