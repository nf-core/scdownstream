process ADATA_GENEANNOTATION {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/bd/bd368235e871e3dc9734b1966c5cd7a08c8adb888e4251649e61351738b0efd3/data'
        : 'community.wave.seqera.io/library/mygene_anndata_pandas_python_pruned:d0e87fe886b90783'}"

    input:
    tuple val(meta), path(h5ad)
    path gene_table, stageAs: 'reference/*'
    val species

    output:
    tuple val(meta), path("*.parquet"), emit: var
    tuple val(meta), path("*.csv"), emit: csv
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}_gene_annotation"
    template('geneannotation.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_gene_annotation"
    """
    echo ",gene_biotype,chromosome,biotype_group,gene_annotation_ambiguous" > ${prefix}.csv
    touch ${prefix}.parquet
    touch versions.yml
    """
}
