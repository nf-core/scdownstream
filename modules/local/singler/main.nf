process CELLTYPES_SINGLER {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/60/607b911165984650b5522127f1d1008ee6bb30202f5917797249848499601e7c/data'
        : 'community.wave.seqera.io/library/bioconductor-anndatar_bioconductor-hdf5array_bioconductor-rhdf5_bioconductor-singlecellexperiment_pruned:72341f1012cc1325'}"

    input:
    tuple val(meta), path(h5ad), val(symbol_col), val(counts_layer)
    tuple val(meta2), val(names), val(labels), path(references, arity: '1..*', stageAs: 'input/reference??/*')

    output:
    tuple val(meta), path("${prefix}_predictions.parquet"), emit: obs
    tuple val(meta), path("${prefix}_annotation_columns.csv"), emit: annotation_columns
    tuple val(meta), path("${prefix}_*_distribution.pdf"), emit: distribution
    tuple val(meta), path("${prefix}_*_heatmap.pdf"), emit: heatmap
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    counts_layer = counts_layer ?: "X"
    template('singleR.R')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    def plots = names.collect { name -> "touch \"${prefix}_${name}_distribution.pdf\" \"${prefix}_${name}_heatmap.pdf\"" }.join('\n')
    """
    ${plots}
    touch ${prefix}_predictions.parquet
    echo "obs_column,aggregatable" > ${prefix}_annotation_columns.csv
    touch versions.yml
    """
}
