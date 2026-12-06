process ADATA_SPLITCOL {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/17/17bc9b050393480f62c77a637d1358402474547f2af05879f3849ef7afb52d22/data'
        : 'community.wave.seqera.io/library/anndata_python_pyyaml:e42f27ae8d9e5a1a'}"

    input:
    tuple val(meta), path(h5ad)
    val column

    output:
    tuple val(meta), path("*.h5ad"), emit: h5ad
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    template('split_column.py')

    stub:
    if (h5ad.name in ['A.h5ad', 'B.h5ad']) {
        error("Subset output path already exists: ${h5ad.name}")
    }
    """
    touch A.h5ad
    touch B.h5ad
    touch versions.yml
    """
}
