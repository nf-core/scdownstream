process PYDESEQ2_DIFFERENTIAL {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/4c/4ca66d09a8b04a5940ff9ff54532c81d75f75ad748b96e9800fd1aa59bec6a31/data'
        : 'community.wave.seqera.io/library/pydeseq2_differential:c1892c16a33061da'}"

    input:
    tuple val(meta), path(h5ad)
    val design_formula
    val reference_condition

    output:
    tuple val(meta), path("${prefix}_*_results.parquet"), emit: results
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template('differential.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_stratum_results.parquet
    touch versions.yml
    """
}
