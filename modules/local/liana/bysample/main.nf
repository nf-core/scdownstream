process LIANA_BYSAMPLE {
    tag "${meta.id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/56/564c4e12a0ec27403320106b70d8a448a69df69c82a937afa67cac094aba5362/data'
        : 'community.wave.seqera.io/library/liana_cell2cell_pyyaml:edfc41e1f1e5dc9d'}"

    input:
    tuple val(meta), path(h5ad)
    val obs_key
    val context_key
    val n_perms
    val max_cells
    val subsample_strategy
    val subsample_seed
    val apply_log1p
    val species

    output:
    tuple val(meta), path("${prefix}.csv.gz"), emit: results, optional: true
    tuple val(meta), path("${prefix}_contexts.tsv"), emit: contexts, optional: true
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template('bysample.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo -n | gzip > "${prefix}.csv.gz"
    touch "${prefix}_contexts.tsv"
    touch "versions.yml"
    """
}
