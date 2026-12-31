process MEGAHIT_ASSEMBLY {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::megahit=1.2.9"
    container "quay.io/biocontainers/megahit:1.2.9--haf24da9_8"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.megahit.fna"), emit: assembly
    path "versions.yml", emit: versions

    script:
    """
    megahit -1 ${reads[0]} -2 ${reads[1]} -t ${task.cpus} --min-contig-len 500 -o megahit_out
    cp megahit_out/final.contigs.fa ${meta.id}.megahit.fna
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        megahit: \$(megahit --version 2>&1 | sed 's/MEGAHIT v//')
    END_VERSIONS
    """

    stub:
    """
    printf '>contig1\\nACGTACGTACGT\\n' > ${meta.id}.megahit.fna
    echo '"${task.process}": stub' > versions.yml
    """
}
