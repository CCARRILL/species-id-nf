process SKANI_DIST {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::skani=0.2.2"
    container "quay.io/biocontainers/skani:0.2.2--ha6fb395_2"

    input:
    tuple val(meta), path(assembly), path(ref_files), path(refs_json), path(refs_list)

    output:
    tuple val(meta), path("${meta.id}.skani.tsv"), path(refs_json), path("${meta.id}.skani.log"), emit: dist
    path "versions.yml", emit: versions

    script:
    """
    # Drop the placeholder empty reference if it was created.
    grep -v 'EMPTY.fna.gz' ${refs_list} > refs.clean.list || true
    if [ -s refs.clean.list ]; then
        # skani can skip an unreadable reference and still exit 0. Keep stderr
        # so parse_skani can treat skipped files as failed comparisons.
        skani dist -t ${task.cpus} -q ${assembly} --rl refs.clean.list --min-af 15 -o ${meta.id}.skani.tsv 2> ${meta.id}.skani.log
    else
        printf 'Ref_file\\tQuery_file\\tANI\\tAlign_fraction_ref\\tAlign_fraction_query\\n' > ${meta.id}.skani.tsv
        echo 'no readable references supplied to skani' > ${meta.id}.skani.log
    fi
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        skani: \$(skani --version 2>&1 | head -n1)
    END_VERSIONS
    """

    stub:
    """
    printf 'Ref_file\\tQuery_file\\tANI\\tAlign_fraction_ref\\tAlign_fraction_query\\n' > ${meta.id}.skani.tsv
    touch ${meta.id}.skani.log
    echo '"${task.process}": stub' > versions.yml
    """
}
