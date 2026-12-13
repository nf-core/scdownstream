process SCIMILARITY_TEST_FIXTURE {
    label 'process_single'

    conda "${moduleDir}/../environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/06/0648cc3712e639ff28425b32ce23ce9426fbb05c3bf0b6980a1cfe7e7ba2c23d/data'
        : 'community.wave.seqera.io/library/python_anndata_pyarrow_pyyaml_pruned:bb1a128a5af6fc5c'}"

    output:
    path 'query.h5ad', emit: query
    path 'embedded.h5ad', emit: embedded
    path 'model', emit: model

    script:
    template('model_fixture.py')
}
