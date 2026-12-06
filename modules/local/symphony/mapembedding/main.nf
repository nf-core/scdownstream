process SYMPHONY_MAPEMBEDDING {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/45/4514285db6a5f54d3349c911955d3bae95c740331095e19897292fd4bf1fc597/data'
        : 'community.wave.seqera.io/library/pandas_pyarrow_python_pyyaml_pruned:91a1cb9074a58f2b'}"

    input:
    tuple val(meta), path(h5ad, stageAs: 'input/query.h5ad')
    tuple val(meta2), path(reference_h5ad, stageAs: 'reference/reference.h5ad')
    val batch_col
    val counts_layer

    output:
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "X_${prefix}.parquet", emit: obsm
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template('map_embedding.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.h5ad
    touch X_${prefix}.parquet
    touch versions.yml
    """
}
