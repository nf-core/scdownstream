// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process CELLBENDER_REMOVEBACKGROUND {
    tag "${meta.id}"
    label 'process_medium'
    label 'process_long'
    label 'process_gpu'

    conda "${moduleDir}/${task.accelerator ? 'environment.gpu.yml' : 'environment.yml'}"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? (task.accelerator
            ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/da/da5f7e4133cfc4f1b7044c2aaec7723444656284a4701eb78a033ef5a58161d3/data'
            : 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/5b/5b5c128de14d5f9ae914eeab43aea7aee2a0994f3a57fd98e1a1b6656df34d34/data')
        : (task.accelerator
            ? 'community.wave.seqera.io/library/cellbender_python_pytorch-gpu_cuda-version_webcolors@sha256:b08383a15b85a16287e384e71d39a36a962f2d4477c0ce65918670d473c1de94'
            : 'community.wave.seqera.io/library/cellbender_python_pytorch_webcolors:4643692df2dc7df0')}"

    input:
    tuple val(meta), path(h5ad)

    output:
    tuple val(meta), path("${prefix}.h5")               , emit: h5
    tuple val(meta), path("${prefix}_filtered.h5")      , emit: filtered_h5
    tuple val(meta), path("${prefix}_posterior.h5")     , emit: posterior_h5
    tuple val(meta), path("${prefix}_cell_barcodes.csv"), emit: barcodes
    tuple val(meta), path("${prefix}_metrics.csv")      , emit: metrics
    tuple val(meta), path("${prefix}_report.html")      , emit: report, optional: true
    tuple val(meta), path("${prefix}.pdf")              , emit: pdf
    tuple val(meta), path("${prefix}.log")              , emit: log
    tuple val(meta), path("ckpt.tar.gz")                , emit: checkpoint
    // The Bioconda 0.4.0 build retains the 0.3.2 Python distribution metadata.
    tuple val("${task.process}"), val('cellbender'), eval('python3 -c \'from importlib.metadata import version; from pathlib import Path; import sys; print(next((record.stem.split("-")[1] for record in Path(sys.prefix, "conda-meta").glob("cellbender-*.json")), version("cellbender")))\''), emit: versions_cellbender, topic: versions

    tuple val("${task.process}"), val('python'), eval('python3 -c \'import platform; print(platform.python_version())\'')                     , emit: versions_python   , topic: versions
    tuple val("${task.process}"), val('pytorch'), eval('python3 -c \'from importlib.metadata import version; print(version("torch"))\'')      , emit: versions_pytorch  , topic: versions
    tuple val("${task.process}"), val('webcolors'), eval('python3 -c \'from importlib.metadata import version; print(version("webcolors"))\''), emit: versions_webcolors, topic: versions
    tuple val("${task.process}"), val('cuda'), eval('python3 -c \'import torch; print(torch.version.cuda or "no CUDA available")\'')          , emit: versions_cuda     , topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    if ("${prefix}.h5" == h5ad.name) {
        error("Output name matches an input file. Set task.ext.prefix to a different name.")
    }
    args    = task.ext.args ?: ""
    use_gpu = task.accelerator ? "--cuda" : ""
    """
        TMPDIR=. cellbender remove-background \
            ${args} \
            --cpu-threads ${task.cpus} \
            ${use_gpu} \
            --input "${h5ad}" \
            --output "${prefix}.h5"
        """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    if ("${prefix}.h5" == h5ad.name) {
        error("Output name matches an input file. Set task.ext.prefix to a different name.")
    }
    """
        touch "${prefix}.h5"
        touch "${prefix}_filtered.h5"
        touch "${prefix}_posterior.h5"
        touch "${prefix}_cell_barcodes.csv"
        touch "${prefix}_metrics.csv"
        touch "${prefix}_report.html"
        touch "${prefix}.pdf"
        touch "${prefix}.log"
        # The GPU image omits the gzip command.
        if ! command -v gzip > /dev/null; then
            gzip() {
                python3 -c 'import gzip, sys; sys.stdout.buffer.write(gzip.compress(sys.stdin.buffer.read(), compresslevel=6, mtime=0))'
            }
        fi
        echo "" | gzip > ckpt.tar.gz
        """
}
