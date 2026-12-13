process SCRAN_NORMALIZATION {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/13/135d908b041e8b29199e3ffd4bb2ccdfc302e074f31b3b23c7f8d02b65e12352/data'
        : 'community.wave.seqera.io/library/bioconductor-scran_bioconductor-scuttle_bioconductor-scater_bioconductor-anndatar_pruned:3f12b5aeb80aefa2'}"

    input:
    tuple val(meta), path(h5ad, stageAs: 'input/query.h5ad')

    output:
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template('normalization.R')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.h5ad
    touch versions.yml
    """
}
