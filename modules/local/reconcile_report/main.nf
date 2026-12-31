process RECONCILE_REPORT {
    tag "$meta.id"
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "quay.io/biocontainers/python:3.12.12"

    input:
    tuple val(meta), path(assembly_json), path(mash_json), path(rrna_json), path(ani_json), path(rmlst_json), val(reads_provided)
    path thresholds_json

    output:
    tuple val(meta), path("${meta.id}_summary.tsv"), path("${meta.id}_report.txt"), path("${meta.id}_results.json"), emit: report
    path "versions.yml", emit: versions

    script:
    def reads_flag = reads_provided ? '--reads-provided' : ''
    """
    reconcile_and_report.py \\
        --sample ${meta.id} \\
        --assembly-json ${assembly_json} \\
        --mash-json ${mash_json} \\
        --rrna-json ${rrna_json} \\
        --ani-json ${ani_json} \\
        --rmlst-json ${rmlst_json} \\
        --thresholds-json ${thresholds_json} \\
        ${reads_flag} \\
        --outdir .
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    printf 'sample\\tverdict\\n${meta.id}\\tambiguous / check manually\\n' > ${meta.id}_summary.tsv
    echo 'stub report' > ${meta.id}_report.txt
    echo '{}' > ${meta.id}_results.json
    echo '"${task.process}": stub' > versions.yml
    """
}
