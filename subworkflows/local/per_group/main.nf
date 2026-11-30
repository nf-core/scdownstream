include { SCANPY_PAGA                       } from '../../../modules/local/scanpy/paga'
include { LIANA_RANKAGGREGATE               } from '../../../modules/local/liana/rankaggregate'
include { LIANA_BYSAMPLE                    } from '../../../modules/local/liana/bysample'
include { CELL2CELL_TENSOR                  } from '../../../modules/local/cell2cell/tensor'
include { DECOUPLER_NETWORK as CELL2CELL_PROGENY } from '../../../modules/local/decoupler/network'
include { DIFFERENTIAL_EXPRESSION           } from '../differential_expression'
include { CLUSTER_ANNOTATION                } from '../cluster_annotation'
include { DECOUPLER                         } from '../decoupler'
include { ARBORETO_GRNBOOST2                } from '../../../modules/local/arboreto/grnboost2'
include { resolveDeMethodsWithPrerequisites } from '../utils_nfcore_scdownstream_pipeline'
include { cellLevelDeMethods                } from '../utils_nfcore_scdownstream_pipeline'
include { pseudobulkingEnabled              } from '../utils_nfcore_scdownstream_pipeline'
include { rankGenesGroupsAnalysisEnabled    } from '../utils_nfcore_scdownstream_pipeline'
include { hasMultipleObsGroups              } from '../utils_nfcore_scdownstream_pipeline'
include { decouplerEnabled                  } from '../utils_nfcore_scdownstream_pipeline'
include { grnEnabled                        } from '../utils_nfcore_scdownstream_pipeline'

workflow PER_GROUP {
    take:
    ch_h5ad_with_neighbors         // channel: [ meta, h5ad ]
    ch_h5ad_no_neighbors           // channel: [ meta, h5ad ]
    skip_liana                     //   value: boolean
    liana_n_perms                  //   value: integer
    liana_max_cells                //   value: integer or null
    liana_subsample_strategy       //   value: string
    liana_subsample_seed           //   value: integer
    cell2cell                      //   value: boolean
    cell2cell_rank                 //   value: integer or null
    cell2cell_seed                 //   value: integer
    cytetype_study_context         //   value: string
    de_methods_default             //   value: string
    pseudobulk                     //   value: boolean
    pseudobulk_min_num_cells       //   value: integer
    pseudobulk_min_total_counts    //   value: integer
    ch_per_cell_annotation_columns // channel: string
    reference_condition            //   value: string
    interesting_genes              //   value: string (path) or []
    species                        //   value: string
    decoupler                      //   value: boolean
    decoupler_resources            //   value: string
    decoupler_network              //    path: file or []
    decoupler_method               //   value: string
    decoupler_min_targets          //   value: integer
    grn                            //   value: boolean
    grn_tfs                        //    path: file or []
    grn_n_top_genes                //   value: integer
    grn_min_cells                  //   value: integer
    grn_max_links                  //   value: integer
    grn_seed                       //   value: integer

    main:
    ch_uns           = channel.empty()
    ch_multiqc_files = channel.empty()
    ch_h5ad          = channel.empty()

    SCANPY_PAGA(
        ch_h5ad_with_neighbors
            .filter { meta, _h5ad -> meta.analyses == null || 'paga' in meta.analyses }
            .filter { meta, h5ad -> hasMultipleObsGroups(meta, h5ad, 'SCANPY_PAGA') }
    )
    ch_uns           = ch_uns.mix(SCANPY_PAGA.out.uns)
    ch_multiqc_files = ch_multiqc_files.mix(SCANPY_PAGA.out.multiqc_files)

    // Normalisation writes derived layers; X retains selected analysis counts.
    def liana_apply_log1p = true

    if (!skip_liana) {
        LIANA_RANKAGGREGATE(
            ch_h5ad_no_neighbors
                .filter { meta, _h5ad -> meta.analyses == null || 'liana' in meta.analyses }
                .filter { meta, h5ad -> hasMultipleObsGroups(meta, h5ad, 'LIANA_RANKAGGREGATE') },
            liana_n_perms,
            liana_max_cells ?: 0,
            liana_subsample_strategy,
            liana_subsample_seed,
            liana_apply_log1p,
            species,
        )
        ch_uns           = ch_uns.mix(LIANA_RANKAGGREGATE.out.uns)
        ch_multiqc_files = ch_multiqc_files.mix(LIANA_RANKAGGREGATE.out.multiqc_files)
    }

    if (cell2cell) {
        ch_cell2cell = ch_h5ad_no_neighbors
            .filter { meta, _h5ad -> meta.analyses == null || 'cell2cell' in meta.analyses }
            .multiMap { meta, h5ad ->
                adata: [meta, h5ad]
                obs_key: meta.obs_key ?: 'leiden'
                context_key: meta.donor_col ?: 'donor'
            }
        LIANA_BYSAMPLE(
            ch_cell2cell.adata,
            ch_cell2cell.obs_key,
            ch_cell2cell.context_key,
            liana_n_perms,
            liana_max_cells ?: 0,
            liana_subsample_strategy,
            liana_subsample_seed,
            liana_apply_log1p,
            species,
        )

        ch_tensor_inputs = LIANA_BYSAMPLE.out.results.join(LIANA_BYSAMPLE.out.contexts)
        def organism = (species ?: '').trim().toLowerCase()
        if (organism in ['', 'homo_sapiens', 'hsapiens', 'hs']) {
            organism = 'human'
        }
        else if (organism in ['mus_musculus', 'mmusculus', 'mm']) {
            organism = 'mouse'
        }
        def progeny_request = [[id: 'progeny'], []]
        CELL2CELL_PROGENY(ch_tensor_inputs.take(1).map { progeny_request }, organism)
        ch_progeny = CELL2CELL_PROGENY.out.network
            .ifEmpty(progeny_request)
            .first()

        CELL2CELL_TENSOR(
            ch_tensor_inputs,
            LIANA_BYSAMPLE.out.results.map { meta, _results -> meta.donor_col ?: 'donor' },
            cell2cell_rank ?: '',
            cell2cell_seed,
            ch_progeny,
        )
        ch_multiqc_files = ch_multiqc_files.mix(CELL2CELL_TENSOR.out.multiqc_files)
    }

    ch_h5ad_for_de = ch_h5ad_no_neighbors
        .map { meta, h5ad ->
            [meta + resolveDeMethodsWithPrerequisites(meta, de_methods_default, cytetype_study_context), h5ad]
        }

    ch_h5ad_de = ch_h5ad_for_de
        .filter { meta, _h5ad ->
            def m = meta.de_methods_resolved
            (rankGenesGroupsAnalysisEnabled(meta) && m.intersect(cellLevelDeMethods())) ||
                pseudobulkingEnabled(meta, pseudobulk, decoupler) ||
                ((meta.analyses == null || 'de' in meta.analyses) && 'edgepython_sc' in m)
        }

    DIFFERENTIAL_EXPRESSION(
        ch_h5ad_de,
        pseudobulk,
        decoupler,
        pseudobulk_min_num_cells,
        pseudobulk_min_total_counts,
        reference_condition,
        interesting_genes,
    )
    ch_uns           = ch_uns.mix(DIFFERENTIAL_EXPRESSION.out.uns)
    ch_multiqc_files = ch_multiqc_files.mix(DIFFERENTIAL_EXPRESSION.out.multiqc_files)
    ch_h5ad          = ch_h5ad.mix(DIFFERENTIAL_EXPRESSION.out.h5ad)

    if (decoupler) {
        DECOUPLER(
            DIFFERENTIAL_EXPRESSION.out.pseudobulk_h5ad
                .filter { meta, _h5ad -> decouplerEnabled(meta, decoupler) },
            DIFFERENTIAL_EXPRESSION.out.pseudobulk_de_results
                .filter { meta, _results -> decouplerEnabled(meta, decoupler) },
            decoupler_resources,
            decoupler_network,
            species,
            decoupler_method,
            decoupler_min_targets,
        )
        ch_uns           = ch_uns.mix(DECOUPLER.out.uns)
        ch_multiqc_files = ch_multiqc_files.mix(DECOUPLER.out.multiqc_files)
    }

    if (grn) {
        ARBORETO_GRNBOOST2(
            ch_h5ad_no_neighbors
                .filter { meta, _h5ad -> grnEnabled(meta, grn) },
            grn_tfs,
            grn_n_top_genes,
            grn_min_cells,
            grn_max_links,
            grn_seed,
        )
        ch_uns = ch_uns.mix(ARBORETO_GRNBOOST2.out.uns)
    }

    CLUSTER_ANNOTATION(
        ch_h5ad_no_neighbors,
        ch_h5ad,
        ch_per_cell_annotation_columns,
        cytetype_study_context,
    )
    ch_obs = CLUSTER_ANNOTATION.out.obs

    emit:
    uns           = ch_uns
    multiqc_files = ch_multiqc_files.flatten()
    h5ad          = ch_h5ad
    obs           = ch_obs
}
