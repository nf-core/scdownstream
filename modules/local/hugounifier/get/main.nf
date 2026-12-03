process HUGOUNIFIER_GET {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/7d/7d0d8604f4681d37b46850871efd733be8206df7088100a4020f1860a9cea1c1/data'
        : 'community.wave.seqera.io/library/hugo_unifier:2a5a3fafb4d2834f'}"

    input:
    tuple val(meta), val(names), path(h5ads, stageAs: 'input/file_?.h5ad')

    output:
    tuple val(meta), path("${meta.id}/*.csv"), emit: changes
    tuple val("${task.process}"), val('hugo-unifier'), eval('hugo-unifier --version | grep -oP "(?<=version )[\\d.]+"'), emit: versions_hugo_unifier, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def files = [h5ads].flatten()
    if (names.size() != files.size() || names.toSet().size() != names.size()) {
        error("Supply one distinct dataset name per H5AD input")
    }
    def input = [names, files]
        .transpose()
        .collect { name, h5ad ->
            def argument = "${name}:${h5ad}".replace("'", "'\"'\"'")
            "-i '${argument}'"
        }
        .join(' ')
    """
    hugo-unifier get -o "${meta.id}" ${input}
    """

    stub:
    if (names.size() != [h5ads].flatten().size() || names.toSet().size() != names.size()) {
        error("Supply one distinct dataset name per H5AD input")
    }
    def outputs = names
        .collect { name ->
            def filename = "${meta.id}/${name}.csv".replace("'", "'\"'\"'")
            "'${filename}'"
        }
        .join(' ')
    """
    mkdir -p "${meta.id}"
    touch -- ${outputs}
    """
}
