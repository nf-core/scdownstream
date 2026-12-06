process ADATA_PREPCELLXGENE {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a5/a59d9ef4acde94a0a47bad4d0b4ac20f93bf33286f44bf3fa8d6ae8e77dac5e5/data'
        : 'community.wave.seqera.io/library/python-igraph_python_pyyaml_scanpy_pruned:84bae2fa778d6e29'}"

    input:
    tuple val(meta), path(h5ad)
    val apply_log1p

    output:
    tuple val(meta), path("*.h5ad"), emit: h5ad
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    if ("${prefix}.h5ad" == "${h5ad}") {
        error("Input and output names are the same, use \"task.ext.prefix\" to disambiguate!")
    }
    template('prepcellxgene.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    if ("${prefix}.h5ad" == "${h5ad}") {
        error("Input and output names are the same, use \"task.ext.prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.h5ad
    touch versions.yml
    """
}
