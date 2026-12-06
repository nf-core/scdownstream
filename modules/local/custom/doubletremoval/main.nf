process CUSTOM_DOUBLETREMOVAL {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/33/337c9ec78c7116e57a778c95438fbc4a1409645b7bb0320ed4004cba6912b611/data'
        : 'community.wave.seqera.io/library/pyarrow_python_anndata_matplotlib-base_pruned:dba4a0276e6cdad1'}"

    input:
    tuple val(meta), path(h5ad, stageAs: 'input/*'), val(methods), path(predictions, stageAs: 'predictions/*', arity: '1..*')
    val threshold
    val removal

    output:
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    tuple val(meta), path("${prefix}.obs.parquet"), emit: obs
    path "${prefix}_mqc.json", emit: multiqc_files, optional: true
    path "versions.yml", emit: versions, topic: versions
    path "${prefix}_predictions_mqc.png", emit: plots, optional: true

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template('doubletremoval.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.h5ad
    touch ${prefix}.obs.parquet
    if ${methods.size() > 1 ? 'true' : 'false'}; then
        touch "${prefix}_predictions_mqc.png"
        touch "${prefix}_mqc.json"
    fi
    touch versions.yml
    """
}
