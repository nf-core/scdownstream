process ADATA_SUBSETVAR {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dc/dc412a058b667f98e956eb3e452afe025f4c390ccbe6b47254083011ed7791cd/data'
        : 'community.wave.seqera.io/library/anndata_python_pyyaml_numpy:35dfef83d7f349fe'}"

    input:
    tuple val(meta), path(h5ad, stageAs: 'input/*')
    val column

    output:
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template('subsetvar.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.h5ad
    touch versions.yml
    """
}
