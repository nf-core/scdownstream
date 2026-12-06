process ADATA_SPLITEMBEDDINGS {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/01/01d4ce1b59c7970e3adcc1eb7030221acd4539274dcc6cbd5e0d87ce3ea512a1/data'
        : 'community.wave.seqera.io/library/python-igraph_python_pyyaml_scanpy_anndata:cfa5a9eab8d52ac9'}"

    input:
    tuple val(meta), path(h5ad, stageAs: 'input/*')
    val embeddings

    output:
    tuple val(meta), path("*.h5ad"), emit: h5ad
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    template('split_embeddings.py')

    stub:
    if (!embeddings) {
        error("No embeddings to split.")
    }
    def outputs = embeddings
        .collect { embedding ->
            def filename = "${embedding}.h5ad".replace("'", "'\"'\"'")
            "'${filename}'"
        }
        .join(' ')
    """
    touch -- ${outputs}
    touch versions.yml
    """
}
