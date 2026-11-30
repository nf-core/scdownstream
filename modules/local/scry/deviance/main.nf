process SCRY_DEVIANCE {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/45/45901e03bd44949ad5b11dea802579c7e1d18638086281fcc26202d9db7537f4/data'
        : 'community.wave.seqera.io/library/scry_deviance:6d5e52d3e9cc908f'}"

    input:
    tuple val(meta), path(h5ad, stageAs: 'input/query.h5ad')
    val n_genes
    path excluded_genes, stageAs: 'input/excluded_genes.txt'
    val batch_col

    output:
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "${prefix}_features.parquet", emit: var
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    feature_prefix = task.ext.prefix ?: "${meta.id}"
    prefix = feature_prefix.replace(':', '_')
    template('deviance.R')

    stub:
    prefix = (task.ext.prefix ?: "${meta.id}").replace(':', '_')
    """
    touch "${prefix}.h5ad" "${prefix}_features.parquet"
    touch versions.yml
    """
}
