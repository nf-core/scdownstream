process SOUPX {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0c/0c0b6325579ee627b224b0cef44121927d9fb5535981b1bbfe028472d3527cd0/data'
        : 'community.wave.seqera.io/library/bioconductor-anndatar_bioconductor-rhdf5_r-seurat_r-soupx:d3ea3dd024a891ec'}"

    input:
    tuple val(meta), path(h5ad, stageAs: 'filtered/*'), path(raw, stageAs: 'raw/*')
    val cluster_resolution
    val input_layer
    val output_layer

    output:
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template('soupx.R')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}.h5ad"
    touch versions.yml
    """
}
