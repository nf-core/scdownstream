process ADATA_MYGENE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/76/76f6e217817ad0865dbf64b8de14a9115cca986b9967725e5dfbee662c2fa587/data'
        : 'community.wave.seqera.io/library/mygene_anndata_python_pyarrow_pyyaml:caf5eb863cc384b9'}"

    input:
    tuple val(meta), path(h5ad, stageAs: 'input/*')
    val species
    val input_col

    output:
    tuple val(meta), path("*.h5ad"), emit: h5ad
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template('mygene.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.h5ad
    touch versions.yml
    """
}
