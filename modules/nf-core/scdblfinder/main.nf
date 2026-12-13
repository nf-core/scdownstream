// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process SCDBLFINDER {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/6f/6ff7fb97afe4c472d2c06453662fa48c8581c4322486a0f7acc5344772a4db76/data'
        : 'community.wave.seqera.io/library/bioconductor-anndatar_bioconductor-biocparallel_bioconductor-rhdf5_bioconductor-scdblfinder_pruned:4b99fdb5128561ef'}"

    input:
    tuple val(meta), path(h5ad)

    output:
    tuple val(meta), path("${prefix}.h5ad")               , emit: h5ad
    tuple val(meta), path("${prefix}.predictions.parquet"), emit: predictions
    tuple val(meta), path("${prefix}.scores.parquet")     , emit: scores
    path "versions.yml"                                   , emit: versions_scdblfinder, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    args   = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}_scdblfinder"
    if (prefix == '__index__') {
        error("Output prefix '__index__' is reserved for cell identifiers")
    }
    if (h5ad.name == "${prefix}.h5ad") {
        error("Input and output names are the same, set task.ext.prefix to a different name.")
    }
    template('scdblfinder.R')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_scdblfinder"
    if (prefix == '__index__') {
        error("Output prefix '__index__' is reserved for cell identifiers")
    }
    if (h5ad.name == "${prefix}.h5ad") {
        error("Input and output names are the same, set task.ext.prefix to a different name.")
    }
    """
    touch "${prefix}.h5ad"
    touch "${prefix}.predictions.parquet"
    touch "${prefix}.scores.parquet"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(Rscript -e "cat(as.character(getRversion()))")
        scdblfinder: \$(Rscript -e "suppressMessages(library(scDblFinder)); cat(as.character(packageVersion('scDblFinder')))")
        anndatar: \$(Rscript -e "suppressMessages(library(anndataR)); cat(as.character(packageVersion('anndataR')))")
        singlecellexperiment: \$(Rscript -e "suppressMessages(library(SingleCellExperiment)); cat(as.character(packageVersion('SingleCellExperiment')))")
        biocparallel: \$(Rscript -e "suppressMessages(library(BiocParallel)); cat(as.character(packageVersion('BiocParallel')))")
        rhdf5: \$(Rscript -e "cat(as.character(packageVersion('rhdf5')))")
        arrow: \$(Rscript -e "cat(as.character(packageVersion('arrow')))")
        tidyverse: \$(Rscript -e "cat(as.character(packageVersion('tidyverse')))")
        xgboost: \$(Rscript -e "cat(as.character(packageVersion('xgboost')))")
    END_VERSIONS
    """
}
