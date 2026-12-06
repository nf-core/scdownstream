process ADATA_MERGEEMBEDDINGS {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/12/12a1287a4601394597c0ccbfbd65c336d3375ff2d819eb2a50c7ec0971778fd3/data'
        : 'community.wave.seqera.io/library/leidenalg_pandas_pyarrow_python-igraph_pruned:10668193839f80ae'}"

    input:
    tuple val(meta), val(integration_key), path(integrated, stageAs: 'integrated/integrated.h5ad'), path(base, stageAs: 'base/*'), path(combined, stageAs: 'combined/*')

    output:
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path ("${prefix}.parquet"), emit: obs, optional: true
    path ("X_${prefix}.parquet"), emit: obsm
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template('merge_embeddings.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.h5ad
    if [ "${integration_key}" = "scanvi" ]; then
        touch "${prefix}.parquet"
    fi
    touch X_${prefix}.parquet
    touch versions.yml
    """
}
