process RMLST_BLAST {
    tag "$meta.id"
    label 'process_medium'
    label 'error_ignore'

    conda "bioconda::blast=2.16.0"
    container "quay.io/biocontainers/blast:2.16.0--h66d330f_5"

    input:
    tuple val(meta), path(assembly)
    path rmlst_db

    output:
    tuple val(meta), path("${meta.id}.rmlst.blastn.tsv"), emit: hits, optional: true
    path "versions.yml", emit: versions, optional: true

    script:
    // Concatenate user-supplied allele FASTA files. Never download the rMLST DB.
    """
    shopt -s nullglob
    files=()
    if [ -f ${rmlst_db}/alleles.fasta ]; then
        files+=(${rmlst_db}/alleles.fasta)
    elif [ -f ${rmlst_db} ]; then
        files+=(${rmlst_db})
    else
        files+=(${rmlst_db}/*.fasta ${rmlst_db}/*.fas ${rmlst_db}/*.fa ${rmlst_db}/*.fna ${rmlst_db}/*.tfa)
        files+=(${rmlst_db}/alleles/*.fasta ${rmlst_db}/alleles/*.fas ${rmlst_db}/alleles/*.fa ${rmlst_db}/alleles/*.tfa)
    fi
    if [ \${#files[@]} -eq 0 ]; then
        echo "No allele FASTA files found in user-supplied rMLST DB" >&2
        touch ${meta.id}.rmlst.blastn.tsv
    else
        cat "\${files[@]}" > rmlst_alleles.fasta
        makeblastdb -in rmlst_alleles.fasta -dbtype nucl -out rmlst_alleles
        blastn -task blastn -query ${assembly} -db rmlst_alleles -num_threads ${task.cpus} \\
            -max_target_seqs 5 \\
            -outfmt "6 qseqid sseqid pident length qlen slen evalue bitscore" \\
            > ${meta.id}.rmlst.blastn.tsv
    fi
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        blast: \$(blastn -version | head -n1 | sed 's/blastn: //')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.rmlst.blastn.tsv
    echo '"${task.process}": stub' > versions.yml
    """
}
