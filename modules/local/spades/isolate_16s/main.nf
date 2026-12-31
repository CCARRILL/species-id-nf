process SPADES_ISOLATE_16S {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::spades=4.2.0 bioconda::megahit=1.2.9"
    container "quay.io/biocontainers/spades:4.2.0--h8d6e82b_2"

    input:
    tuple val(meta), path(r1), path(r2)

    output:
    tuple val(meta), path("${meta.id}.16s_contigs.fa"), emit: contigs
    path "versions.yml", emit: versions

    script:
    // SPAdes --isolate is preferred for a high-coverage 16S recruitment.
    // MEGAHIT is the fallback used by the validated reference implementation.
    // The SPAdes container does not ship MEGAHIT, so an empty contig file is
    // emitted if SPAdes fails; the workflow can still use assembly 16S.
    """
    nreads=\$(gzip -dc ${r1} 2>/dev/null | head -c 1 | wc -c)
    if [ "\$nreads" -eq 0 ]; then
        touch ${meta.id}.16s_contigs.fa
    else
        if spades.py --isolate -1 ${r1} -2 ${r2} -t ${task.cpus} -m 8 -o spades_16s; then
            if [ -s spades_16s/contigs.fasta ]; then
                cp spades_16s/contigs.fasta ${meta.id}.16s_contigs.fa
            else
                touch ${meta.id}.16s_contigs.fa
            fi
        else
            touch ${meta.id}.16s_contigs.fa
        fi
    fi
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        spades: \$(spades.py --version 2>&1 | head -n1)
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.16s_contigs.fa
    echo '"${task.process}": stub' > versions.yml
    """
}
