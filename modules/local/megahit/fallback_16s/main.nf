process MEGAHIT_16S_FALLBACK {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::megahit=1.2.9"
    container "quay.io/biocontainers/megahit:1.2.9--haf24da9_8"

    input:
    tuple val(meta), path(r1), path(r2), path(spades_contigs)

    output:
    tuple val(meta), path("${meta.id}.16s_contigs.fa"), emit: contigs
    path "versions.yml", emit: versions

    script:
    """
    nreads=\$(gzip -dc ${r1} 2>/dev/null | head -c 1 | wc -c)
    if [ -s ${spades_contigs} ]; then
        cp ${spades_contigs} ${meta.id}.16s_contigs.fa
    elif [ "\$nreads" -gt 0 ]; then
        megahit -1 ${r1} -2 ${r2} -t ${task.cpus} --min-contig-len 400 -o megahit_16s || true
        if [ -s megahit_16s/final.contigs.fa ]; then
            cp megahit_16s/final.contigs.fa ${meta.id}.16s_contigs.fa
        else
            touch ${meta.id}.16s_contigs.fa
        fi
    else
        touch ${meta.id}.16s_contigs.fa
    fi
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        megahit: \$(megahit --version 2>&1 | sed 's/MEGAHIT v//')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.16s_contigs.fa
    echo '"${task.process}": stub' > versions.yml
    """
}
