process DECOUPLER_ENRICHMENT {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d2/d2821b036063d6024ae937e9f6cbc1b777333ac3bdcca793f68e1fbe868ae976/data'
        : 'community.wave.seqera.io/library/decoupler_activity:374661b94d4383e8'}"

    input:
    tuple val(meta), path(de_results, stageAs: 'de/*')
    path networks, stageAs: 'networks/*'
    val method
    val tmin

    output:
    tuple val(meta), path("${prefix}_enrichment.parquet"), emit: results, optional: true
    path "${prefix}_decoupler_enrichment.pkl", emit: uns
    path "${prefix}_*_enrichment.png", emit: plots, optional: true
    path "${prefix}_*_enrichment_mqc.json", emit: multiqc_files, optional: true
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: (meta.de_method ? "${meta.id}_${meta.de_method}" : "${meta.id}")
    template('enrichment.py')

    stub:
    prefix = task.ext.prefix ?: (meta.de_method ? "${meta.id}_${meta.de_method}" : "${meta.id}")
    def resource_outputs = [networks]
        .flatten()
        .findAll { network -> network.name.endsWith('.tsv') }
        .collect { network ->
            def basename = "${prefix}_${network.baseName}"
            """
        touch "${basename}_enrichment.png"
        touch "${basename}_enrichment_mqc.json"
        """
        }
        .join('\n')
    """
    if ${resource_outputs ? 'true' : 'false'}; then
        touch "${prefix}_enrichment.parquet"
        ${resource_outputs}
    fi
    touch "${prefix}_decoupler_enrichment.pkl"
    touch versions.yml
    """
}
