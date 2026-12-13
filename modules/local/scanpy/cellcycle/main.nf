process SCANPY_CELLCYCLE {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/8f/8f8e43bfea40f384db72a635038d6dfa776155850b820ae063a3ab458957b561/data'
        : 'community.wave.seqera.io/library/leidenalg_pyarrow_python-igraph_python_pruned:8631c4d5e6493952'}"

    input:
    tuple val(meta), path(h5ad, stageAs: 'input/*')
    path s_genes, stageAs: 'phase_s/*'
    path g2m_genes, stageAs: 'phase_g2m/*'
    val symbol_col

    output:
    tuple val(meta), path("${prefix}.parquet"), emit: obs
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "${prefix}_mqc.json", emit: multiqc_files, optional: true
    path "versions.yml", emit: versions, topic: versions
    path "${prefix}_cell_cycle_scores.png", emit: plots, optional: true

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template('cellcycle.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.parquet
    touch ${prefix}.h5ad
    touch ${prefix}_mqc.json
    touch ${prefix}_cell_cycle_scores.png
    touch versions.yml
    """
}
