process MAKEBLASTDB_16S {
    label 'process_low'

    conda "bioconda::blast=2.16.0"
    container "quay.io/biocontainers/blast:2.16.0--h66d330f_5"

    input:
    path fasta

    output:
    path "blastdb_16s*", emit: db
    val "blastdb_16s", emit: prefix
    path "versions.yml", emit: versions

    script:
    """
    makeblastdb -in ${fasta} -dbtype nucl -parse_seqids -out blastdb_16s
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        blast: \$(blastn -version | head -n1 | sed 's/blastn: //')
    END_VERSIONS
    """

    stub:
    """
    touch blastdb_16s.nhr blastdb_16s.nin blastdb_16s.nsq
    echo '"${task.process}": stub' > versions.yml
    """
}
