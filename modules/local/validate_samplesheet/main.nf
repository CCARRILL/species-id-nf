process VALIDATE_SAMPLESHEET {
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "quay.io/biocontainers/python:3.12.12"

    input:
    path samplesheet

    output:
    path "samplesheet.validated.csv", emit: csv
    path "versions.yml", emit: versions

    script:
    """
    validate_samplesheet.py --samplesheet ${samplesheet} --outdir . --base-dir ${projectDir} --base-dir ${workflow.launchDir} --base-dir ${projectDir}/assets/test
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    cp ${samplesheet} samplesheet.validated.csv
    echo '"${task.process}": stub' > versions.yml
    """
}
