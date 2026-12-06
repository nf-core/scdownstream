process CUSTOM_COLLECTSIZES {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a9/a9c168cc29769ee94fcb175c7f7d97e6a27a4620132c31d8399754dc09659ccf/data'
        : 'community.wave.seqera.io/library/anndata_pandas_python_pyyaml:69abd62231c9aa87'}"

    input:
    tuple val(meta), path(sizes, stageAs: 'input/*')

    output:
    tuple val(meta), path("${prefix}.tsv"), emit: tsv
    path "${prefix}_mqc.json", emit: multiqc_files
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template('collectsizes.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.tsv
    touch ${prefix}_mqc.json
    touch versions.yml
    """
}
