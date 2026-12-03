process PYDESEQ2_DIFFERENTIAL {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/23/231835869da478e27dfcf4682f96898d5eb05a3de5fe6f619d7aeb47b3453aff/data'
        : 'community.wave.seqera.io/library/pydeseq2_differential:4ee9b5d6f95f3dfe'}"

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
    encoded_design = java.util.Base64.getEncoder().encodeToString((design_formula ?: '').toString().getBytes('UTF-8'))
    template('differential.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_stratum_results.parquet
    touch versions.yml
    """
}
