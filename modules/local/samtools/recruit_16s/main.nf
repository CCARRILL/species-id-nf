process SAMTOOLS_RECRUIT_16S {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::samtools=1.21"
    container "quay.io/biocontainers/samtools:1.21--h50ea8bc_0"

    input:
    tuple val(meta), path(sam)

    output:
    tuple val(meta), path("${meta.id}.16s_R1.fq.gz"), path("${meta.id}.16s_R2.fq.gz"), path("recruited.count"), emit: reads
    path "versions.yml", emit: versions

    script:
    // -G 12 keeps a pair if at least one mate mapped to the 16S database.
    """
    samtools view -@ ${task.cpus} -b -G 12 -o recruited.bam ${sam}
    recruited=\$(samtools view -c recruited.bam)
    echo "\$recruited" > recruited.count
    if [ "\$recruited" -ge 20 ]; then
        samtools collate -@ ${task.cpus} -O -u recruited.bam collate_tmp \\
          | samtools fastq -@ ${task.cpus} -1 ${meta.id}.16s_R1.fq.gz -2 ${meta.id}.16s_R2.fq.gz -0 /dev/null -s /dev/null -n -
    else
        printf '' | gzip > ${meta.id}.16s_R1.fq.gz
        printf '' | gzip > ${meta.id}.16s_R2.fq.gz
    fi
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -n1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    """
    printf '' | gzip > ${meta.id}.16s_R1.fq.gz
    printf '' | gzip > ${meta.id}.16s_R2.fq.gz
    echo 0 > recruited.count
    echo '"${task.process}": stub' > versions.yml
    """
}
