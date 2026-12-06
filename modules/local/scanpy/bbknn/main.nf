process SCANPY_BBKNN {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/3a/3a950f95f7d6fcdbfcbc85b1e5f5f8a8c71f1b37b676b0cfe87003ab6ea2e254/data'
        : 'community.wave.seqera.io/library/anndata_pandas_python-igraph_python_pruned:09dbba771723eb99'}"

    input:
    tuple val(meta), path(h5ad, stageAs: 'input/*')
    val batch_col
    val input_layer
    val log_normalize

    output:
    tuple val(meta), path("*.h5ad"), emit: h5ad
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template('bbknn.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.h5ad
    touch versions.yml
    """
}
