// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process SCVITOOLS_SOLO {
    tag "${meta.id}"
    label 'process_medium'
    label 'process_gpu'

    conda "${moduleDir}/${task.accelerator ? 'environment.gpu.yml' : 'environment.yml'}"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? (task.accelerator
            ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/99/99136f70c3058461a5cf9ea2d4563ea5f675c289cb350218d43346177bf3ee70/data'
            : 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/48/4867a52f4a6f4a5216a3c21e2aead3f7eee65495b517c7b332e3bdf8cea13b30/data')
        : (task.accelerator
            ? 'community.wave.seqera.io/library/python_scvi-tools_pyarrow_pytorch-gpu_cuda-version@sha256:3c8294638566e13674f1c34567562d92ef4979f7e2dcc103337a891adeba5437'
            : 'community.wave.seqera.io/library/python_scvi-tools_pyarrow_pytorch-cpu:f0c65d8a2e3eacb6')}"

    input:
    tuple val(meta), path(h5ad)
    val batch_key
    val max_epochs

    output:
    tuple val(meta), path("${prefix}.h5ad")   , emit: h5ad
    tuple val(meta), path("${prefix}.parquet"), emit: predictions
    path "versions.yml"                       , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    if (prefix == '__index__') {
        error("Output prefix '__index__' is reserved for cell identifiers")
    }
    if ("${prefix}.h5ad" == h5ad.name) {
        error("Output name matches an input file. Set task.ext.prefix to a different name.")
    }
    template('solo.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    if (prefix == '__index__') {
        error("Output prefix '__index__' is reserved for cell identifiers")
    }
    if ("${prefix}.h5ad" == h5ad.name) {
        error("Output name matches an input file. Set task.ext.prefix to a different name.")
    }
    """
    export MPLCONFIGDIR=./tmp

    touch "${prefix}.h5ad"
    touch "${prefix}.parquet"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
        scvi: \$(python3 -c 'from importlib.metadata import version; print(version("scvi-tools"))')
        pyarrow: \$(python3 -c 'from importlib.metadata import version; print(version("pyarrow"))')
        torch: \$(python3 -c 'import torch; print(torch.__version__)')
        cuda: \$(python3 -c 'import torch; print(torch.version.cuda or "no CUDA available")')
    END_VERSIONS
    """
}
