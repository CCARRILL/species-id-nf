process BARRNAP {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::barrnap=1.13.1"
    container "quay.io/biocontainers/barrnap:1.13.1--pl5321h663502d_0"

    input:
    tuple val(meta), path(fasta), val(label)

    output:
    tuple val(meta), path("${meta.id}.${label}.barrnap.gff"), path("${meta.id}.${label}.barrnap.fna"), val(label), emit: rrna
    path "versions.yml", emit: versions

    script:
    """
    if [ -s ${fasta} ]; then
        barrnap --kingdom bac --threads ${task.cpus} --outseq ${meta.id}.${label}.barrnap.fna ${fasta} > ${meta.id}.${label}.barrnap.gff
    else
        touch ${meta.id}.${label}.barrnap.gff ${meta.id}.${label}.barrnap.fna
    fi
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        barrnap: \$(barrnap --version 2>&1 | head -n1)
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.${label}.barrnap.gff ${meta.id}.${label}.barrnap.fna
    echo '"${task.process}": stub' > versions.yml
    """
}
