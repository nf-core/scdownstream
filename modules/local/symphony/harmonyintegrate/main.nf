process SYMPHONY_HARMONYINTEGRATE {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/25/255c9f7d816a54dbcb34dfa7cb2b3c16d7dcb391cb1d62a11557314f809f6f53/data'
        : 'community.wave.seqera.io/library/pyarrow_python_pyyaml_scanpy_pruned:72d2e71f5f34cb15'}"

    input:
    tuple val(meta), path(h5ad, stageAs: 'input/query.h5ad')
    val batch_col
    val counts_layer

    output:
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    tuple val(meta), path("${prefix}_reference.h5ad"), emit: reference
    path "X_${prefix}.parquet", emit: obsm
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template('harmonyintegrate.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.h5ad
    touch ${prefix}_reference.h5ad
    touch X_${prefix}.parquet
    touch versions.yml
    """
}
