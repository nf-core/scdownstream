process SCANPY_PEARSONRESIDUALS_HVGS {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/8f/8f8e43bfea40f384db72a635038d6dfa776155850b820ae063a3ab458957b561/data'
        : 'community.wave.seqera.io/library/leidenalg_pyarrow_python-igraph_python_pruned:8631c4d5e6493952'}"

    input:
    tuple val(meta), path(h5ad, stageAs: 'input/*')
    val n_genes
    path excluded_genes, stageAs: 'reference/*'
    val batch_key
    val counts_layer

    output:
    tuple val(meta), path("*.h5ad"), emit: h5ad
    path "*.parquet", emit: var
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template('pearsonresidualshvgs.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    python - <<'PY'
    from pathlib import Path
    prefix = "${prefix}".replace(":", "_")
    Path(f"{prefix}.h5ad").touch()
    Path(f"{prefix}.parquet").touch()
    PY
    touch versions.yml
    """
}
