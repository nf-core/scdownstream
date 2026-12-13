# nf-core/scdownstream: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0.0 - [2026-12-04]

Initial release of nf-core/scdownstream, created with the [nf-core](https://nf-co.re/) template.

### `Changed`

- Upgrade scDblFinder to 1.26.9 with scrapper 1.6.3 on amd64 and arm64, by @nictru and Codex [[#449](https://github.com/nf-core/scdownstream/pull/449)].
- Set the bundled EXPIMAP pathway file as the `expimap_gmt` config default and document its source, by @nictru and Codex [[#430](https://github.com/nf-core/scdownstream/pull/430)].
- Use patched upstream Scanpy filter, Scanpy PCA and SoupX modules and align local module metadata, Conda specifications and nf-test assertions with nf-core conventions, by @nictru and Codex.
- Add compact test profiles for de novo integration, QC only, atlas extension, reference mapping and per-label reintegration, by @nictru and Codex.
- Remove 42 duplicate or narrowly targeted nf-test cases and keep the stubs that check distinct workflow routing, by @nictru and Codex.
- Sync the patched nf-core modules, use the upstream AnnData Barcodes and Untar releases, and switch the CellBender, scAR and SOLO GPU images to CUDA 12.9, by @nictru and Codex.
- Upgrade LIANA to 2.0.0 for aggregate and by-sample interaction scoring and Tensor-cell2cell, by @nictru and Codex [[#411](https://github.com/nf-core/scdownstream/issues/411)]. Keep the 10% expression threshold. LIANA changes scores and row order and adds ligand and receptor expression columns.
- Load AWS full-test samplesheets and analysis plans from a pinned test-datasets commit and use the root Hetzner path for the ISG gene list, by @nictru and Codex.
- Use Scanpy 1.13's native BBKNN for batch integration, by @nictru and Codex. The neighbour search can produce different graph edges and Leiden clusters. [[#420](https://github.com/nf-core/scdownstream/pull/420)].
- Upgrade CellBender to 0.4.0 on Python 3.12, rebuild the CPU image and use CUDA 13.5 in the GPU image, by @nictru and Codex [[#413](https://github.com/nf-core/scdownstream/issues/413)].
- Update the shared CPU and CUDA environments for scVI, scANVI, scAR and SOLO to scvi-tools 1.5.2 and move the GPU runtime to CUDA 13.5, by @nictru and Codex [[#412](https://github.com/nf-core/scdownstream/issues/412)].
- Refresh local module Conda environments and update patched AnnData Barcodes, Quarto, Scrublet and GNU tar containers and locks, by @nictru and Codex.
- Disable the QC report in the AWS `test_full` profile, by @nictru and Codex [[#417](https://github.com/nf-core/scdownstream/pull/417)].
- Share container images across compatible Scanpy, AnnData, LIANA, Cell2Cell, edgePython and decoupler modules, and use a smaller CPU image for SCimilarity, by @nictru and Codex.
- Write tabular AnnData fragments and doublet predictions as Parquet with explicit cell or gene identifiers, retain nested-object and matrix formats, and reject legacy pickle/CSV table inputs, by @nictru and GPT-6.1 Sol [[#397](https://github.com/nf-core/scdownstream/pull/397)].
- Migrate `.github/workflows/awsfulltest.yml` and `.github/workflows/awstest.yml` to `seqeralabs/action-seqera-launch@v1` with `syntax-parser: v2` and `wait: running`, by @nictru and Gemini 4 Neon [[#401](https://github.com/nf-core/scdownstream/pull/401)].
- Replace the compact `test_full` setup with five full-size AWS test profiles (`test_full`, `test_full_raw`, `test_full_mapping`, `test_full_extend`, `test_full_sub`) backed by public Hetzner S3 datasets and a matrix workflow in `.github/workflows/awsfulltest.yml`, by @nictru and Gemini 4 Neon [[#400](https://github.com/nf-core/scdownstream/pull/400)].
- Preserve Boolean doublet calls through merging, by @nictru and GPT-6.1 Sol [[#395](https://github.com/nf-core/scdownstream/pull/395)].
- Preserve doublet scores and classifications in QC and merged AnnData outputs, including runs without cell removal, by @nictru and GPT-6.1 Sol [[#393](https://github.com/nf-core/scdownstream/pull/393)].
- Annotate SCimilarity predictions directly on the input AnnData without copying unrelated data, by @nictru and GPT-6.1 Sol [[#376](https://github.com/nf-core/scdownstream/pull/376)].
- Gzip-compress H5AD outputs from the installed AnnData, CellBender, DoubletDetection, Scrublet, scAR and SOLO modules through tool-recorded patches, by @nictru and GPT-6.1 Sol [[#371](https://github.com/nf-core/scdownstream/pull/371)].
- Type boolean and numeric parameters while retaining config defaults, and require Nextflow 26.04.6 or later, by @nictru and GPT-6.1 Sol [[#359](https://github.com/nf-core/scdownstream/pull/359)].
- Gzip-compress H5AD outputs from local Python and R modules and the QC report, excluding `hugounifier/apply` and nf-core modules, by @nictru and GPT-6.1 Sol [[#357](https://github.com/nf-core/scdownstream/pull/357)].
- Migrate nf-test to compact biological fixtures with shared PCA and reference inputs, retain format and failure-path coverage, and regenerate snapshots, by @nictru and GPT-6.1 Sol [[#356](https://github.com/nf-core/scdownstream/pull/356)].
- Handle empty doublet-overlap plots and nullable reference HVG flags during marker plotting, with regression tests, by @nictru and GPT-6.1 Sol [[#356](https://github.com/nf-core/scdownstream/pull/356)].
- Generate small decoupler networks, sample identifier validation sheets and interesting-gene lists inline in nf-test, by @nictru and GPT-6.1 Sol [[#348](https://github.com/nf-core/scdownstream/pull/348)].
- Name the analysis-count selection flag and samplesheet column `use_ambient_corrected_counts`, without a legacy alias, by @nictru and GPT-6.1 Sol [[#345](https://github.com/nf-core/scdownstream/pull/345)].
- Correct the `cluster_per_label` documentation and describe the two-column samplesheet minimum, optional fields and SoupX input requirement in README, usage and parameter help, by @nictru and GPT-6.1 Sol [[#347](https://github.com/nf-core/scdownstream/pull/347)].
- Reject unsafe sample identifiers during samplesheet validation, preserve supported identifiers exactly and retain the uniqueness constraint, by @nictru and GPT-6.1 Sol ([#339](https://github.com/nf-core/scdownstream/issues/339)).
- Generate the `CUSTOM_VOLCANOPLOT` nf-test input with a `SCANPY_RANKGENESGROUPS` setup block and move the edge-case fixtures and gene list to test-datasets by @nictru and Cursor [[#333](https://github.com/nf-core/scdownstream/pull/333)].
- Migrate local modules to nf-core container metadata, Wave images and Conda lock files by @nictru and Codex [[#311](https://github.com/nf-core/scdownstream/pull/311)].
- Write H5AD strings in the legacy encoding pipeline-wide via `ANNDATA_ALLOW_WRITE_NULLABLE_STRINGS=0`, replacing per-module workarounds, and move `ADATA_MYGENE`, `ADATA_SETINDEX`, `ADATA_UNIFY`, `ADATA_EXTEND` and `ADATA_SPLITCOL` to anndata 0.13 by @nictru [[#311](https://github.com/nf-core/scdownstream/pull/311)].
- Split nf-test CI into a module/subworkflow tier on 4-CPU runners and a pipeline tier on 16-CPU runners with one pipeline test per runner by @nictru [[#317](https://github.com/nf-core/scdownstream/pull/317)].
- Split the nf-test CI module/subworkflow tier into separate `modules` and `subworkflows` categories, and run all three categories from a single `nf-test` matrix job by @nictru and Cursor [[#319](https://github.com/nf-core/scdownstream/pull/319)].
- Use `log1p` normalisation in the per-label pipeline nf-tests, which spent about 10 minutes each in `SCRAN_NORMALIZATION` on the 32k-cell extension base, by @nictru and Cursor [[#319](https://github.com/nf-core/scdownstream/pull/319)].
- Fold the `main_pipeline_build` pipeline test into the `default` test: `-profile test` now also runs Seurat integration and uses the `Adult_COVID19_PBMC` CellTypist model to match the PBMC test data by @nictru [[#317](https://github.com/nf-core/scdownstream/pull/317)].
- Size CPU and memory per process for `-profile test` pipeline runs (`conf/test_resources.config`), based on measured peak usage, so that several tasks share a runner and the pipeline nf-tests run faster by @nictru [[#317](https://github.com/nf-core/scdownstream/pull/317)].
- Parallelise `computeSumFactors` in `SCRAN_NORMALIZATION` over `task.cpus` and use a smaller input for its module test by @nictru [[#317](https://github.com/nf-core/scdownstream/pull/317)].
- Set `KMP_AFFINITY`, `NUMBA_CACHE_DIR` and `MPLCONFIGDIR` pipeline-wide in the `env` scope of `nextflow.config` instead of in each local Python template by @nictru and Cursor [[#318](https://github.com/nf-core/scdownstream/pull/318)].
- Generate the DE inputs of the decoupler enrichment and `decoupler` tests with `DECOUPLER_PSEUDOBULK` and `EDGEPYTHON_DIFFERENTIAL` setup blocks, load the custom network test files from test-datasets, and document that test data must not be committed to this repository, by @nictru and Cursor [[#321](https://github.com/nf-core/scdownstream/pull/321)].
- Move agent conventions from `AGENTS.md` to the pipeline-specific contribution guidelines in `docs/CONTRIBUTING.md` and document pipeline conventions there by @nictru and Cursor [[#318](https://github.com/nf-core/scdownstream/pull/318)].
- Replace the deprecated `QUARTONOTEBOOK` module with `QUARTO_NOTEBOOK` for rendering the QC report by @fasterius [[#312](https://github.com/nf-core/scdownstream/pull/312)].
- Make final AnnData-to-RDS conversion (`ADATA_TORDS`) opt-in via `--tords` (previously always run) by @nictru [[#308](https://github.com/nf-core/scdownstream/pull/308)].
- Restructure `06_per_group` to a context-first hierarchy (`{integration}/{subset}/{leiden|label}/...`) and move former `07_pseudobulk_de` outputs under `06_per_group/.../differential_expression/` by @nictru [[#308](https://github.com/nf-core/scdownstream/pull/308)].
- Prefix published result directories with numeric stage IDs (`01_load_h5ad` through `11_multiqc`) so lexical sort matches pipeline order; nest gene unification under `02_quality_control/unify` by @nictru [[#304](https://github.com/nf-core/scdownstream/pull/304)].
- Align MultiQC section order with the same pipeline sequence via `report_section_order` and `custom_content.order` in `assets/multiqc_config.yml` by @nictru [[#304](https://github.com/nf-core/scdownstream/pull/304)].
- Group raw and unified gene UpSet plots under a shared MultiQC parent section (`genes_upset`) by @nictru [[#304](https://github.com/nf-core/scdownstream/pull/304)].
- Split volcano plotting out of the DE engines into a shared `custom/volcanoplot` module that reads standardised `*_results.parquet` tables by @nictru [[#315](https://github.com/nf-core/scdownstream/pull/315)].
- Group differential expression volcano plots under method-specific MultiQC parents (`{integration}: {method}`) and include the DE method (including Scanpy statistical tests) in section titles by @nictru [[#315](https://github.com/nf-core/scdownstream/pull/315)].
- Use contrast-first MultiQC volcano titles: Scanpy `{groupby}={group} vs rest` with optional within-filter, and PyDESeq2 / edgePython / edgepython_sc `{treatment} vs {reference} (within celltype=...)` by @nictru [[#315](https://github.com/nf-core/scdownstream/pull/315)].
- Collapse Scanpy `rank_genes_groups` volcanoes into one multi-panel figure per comparison scope instead of one PNG per group by @nictru [[#315](https://github.com/nf-core/scdownstream/pull/315)].
- For two-group Scanpy comparisons, show a single `{A} vs {B}` volcano instead of mirrored `{A} vs rest` and `{B} vs rest` panels by @nictru [[#315](https://github.com/nf-core/scdownstream/pull/315)].
- Pass `force_obs_cols` to `ADATA_MERGE` as a process input instead of reading it from `params` by @nictru and Claude [[#324](https://github.com/nf-core/scdownstream/pull/324)].
- Pass `scvi_max_epochs` to `AMBIENT_CORRECTION` as a `take:` input instead of reading `params.scvi_max_epochs` by @nictru and Claude [[#324](https://github.com/nf-core/scdownstream/pull/324)].
- Replace custom `ext` fields in local modules with process inputs or fixed values, and delete `ext` settings that no module reads, following the [nf-core ext key rules](https://nf-co.re/docs/developing/components/ext-args), by @nictru and Claude [[#329](https://github.com/nf-core/scdownstream/pull/329)].
- Train scVI and scANVI in pipeline tests for `params.scvi_max_epochs` epochs (2 in `-profile test`) instead of 5 by @nictru and Claude [[#329](https://github.com/nf-core/scdownstream/pull/329)].
- Remove duplicate and unused parameters (`use_gpu`), the duplicate `process_gpu` block in `conf/base.config` and non-ASCII characters in config comments by @nictru and Claude [[#330](https://github.com/nf-core/scdownstream/pull/330)].
- Update the nf-core modules `cellbender/removebackground`, `scanpy/scrublet`, `scvitools/scar` and `scvitools/solo` and the nf-core subworkflows `utils_nextflow_pipeline`, `utils_nfcore_pipeline` and `h5ad_removebackground_barcodes_cellbender_anndata`, drop the obsolete `scanpy/scrublet` and `cellbender/removebackground` patches, and select GPU containers and devices in local modules from `task.accelerator` instead of `task.ext.use_gpu` by @nictru and Claude [[#327](https://github.com/nf-core/scdownstream/pull/327)].
- Write `versions.yml` with pyyaml instead of a custom serializer in `ADATA_READRDS` and `CELLTYPES_CELLTYPIST` by @nictru and Claude [[#332](https://github.com/nf-core/scdownstream/pull/332)].
- Tidy up the CHANGELOG: fix a broken link, merge duplicate entries, drop empty sections and add PR links and authors by @nictru and Claude [[#328](https://github.com/nf-core/scdownstream/pull/328)].
- Complete tool citations in `CITATIONS.md`, the README and the MultiQC methods description, fix incorrect references, and switch `docs/usage.md` to website admonitions by @nictru and Claude [[#326](https://github.com/nf-core/scdownstream/pull/326)].

### `Added`

- Add optional `--grn` to infer one GRNBoost2 gene regulatory network per group of each clustering, with an analysis-plan token `grn`, an optional transcription factor list and per-group link tables in `uns` and as TSV, building on the 2024 hackathon `grn` branch by @MeyerhoeferNicolai and @AnneHartebrodt ([#119](https://github.com/nf-core/scdownstream/issues/119)) by @kroy3 [[#424](https://github.com/nf-core/scdownstream/pull/424)].
- Add optional `--sex_prediction` to call the sex of each sample from Y chromosome genes and XIST during QC, with per-cell fractions and calls in `adata.obs`, a per-sample summary table and bundled human and mouse gene lists ([#171](https://github.com/nf-core/scdownstream/issues/171)) by @kroy3 [[#423](https://github.com/nf-core/scdownstream/pull/423)].
- Add pretrained human scConcept embeddings via `--integration_methods scconcept`, by @nictru and Codex.
- Add optional `--gene_annotation` to annotate final genes with `gene_biotype`, `chromosome`, a broad `biotype_group` and a `gene_annotation_ambiguous` flag in `adata.var`, from a GTF via `--gene_annotation_gtf` (nf-core module `atlasgeneannotationmanipulation/gtf2featureannotation`) or from MyGene.info ([#173](https://github.com/nf-core/scdownstream/issues/173)) by @kroy3 [[#394](https://github.com/nf-core/scdownstream/pull/394)].
- Add optional global `--scdblfinder_dbr_sd` with inclusive 0-1 validation, default-preserving argument handling and regression tests, by @nictru and GPT-6.1 Sol [[#388](https://github.com/nf-core/scdownstream/pull/388)].
- Accept custom CellTypist model files (local paths or URLs ending in `.pkl`) in `--celltypist_model`, alongside model names ([#213](https://github.com/nf-core/scdownstream/issues/213)) by @kroy3 [[#384](https://github.com/nf-core/scdownstream/pull/384)].
- Add opt-in pathway and transcription factor activity analysis with decoupler (`--decoupler`), scoring pseudobulk profiles and pseudobulk DE contrasts with PROGENy, CollecTRI, MSigDB Hallmark or a custom network (`decoupler/network`, `decoupler/activity`, `decoupler/enrichment`, `decoupler` subworkflow), by @nictru and Cursor [[#321](https://github.com/nf-core/scdownstream/pull/321)].
- Add EmptyDrops from DropletUtils as an alternative empty droplet removal method, selectable with `--empty_droplet_removal emptydrops` and tuned via `--emptydrops_lower` and `--emptydrops_fdr` ([#169](https://github.com/nf-core/scdownstream/issues/169)) by @nictru and Cursor [[#322](https://github.com/nf-core/scdownstream/pull/322)].
- Add opt-in `--tords` to convert the final AnnData object to RDS via `ADATA_TORDS` (off by default) by @nictru [[#308](https://github.com/nf-core/scdownstream/pull/308)].
- Add LIANA rank-aggregate dotplot, circle, and tileplot PNGs with MultiQC embedding by @nictru [[#308](https://github.com/nf-core/scdownstream/pull/308)].
- Add opt-in Tensor-cell2cell analysis: by-sample LIANA (`liana/bysample`) followed by tensor factorisation and sender-receiver loadings-product heatmaps (`cell2cell/tensor`) by @nictru [[#307](https://github.com/nf-core/scdownstream/pull/307)].
- Add volcano plots and optional `--interesting_genes` highlighting for Scanpy, PyDESeq2, edgePython, and edgepython_sc differential expression by @nictru [[#304](https://github.com/nf-core/scdownstream/pull/304)].
- Add CyteType module for automated cell type annotation by @mulbagalamaq [[#281](https://github.com/nf-core/scdownstream/pull/281)].
- Add Pan-human Azimuth per-cell annotation via panhumanpy (`--azimuth`) by @nictru and Claude [[#320](https://github.com/nf-core/scdownstream/pull/320)].
- Add ribosomal/haemoglobin QC metrics by @fasterius [[#277](https://github.com/nf-core/scdownstream/pull/277)].
- Add reporting using Quarto by @fasterius [[#258](https://github.com/nf-core/scdownstream/pull/258)].
- Convert to Nextflow strict mode by @fasterius and @nictru [[#244](https://github.com/nf-core/scdownstream/pull/244)].
- Add `singleR` module for automated cell type annotation by @addityea and @nictru [[#200](https://github.com/nf-core/scdownstream/pull/200)].
- Use topics for software versioning by @fasterius [[#252](https://github.com/nf-core/scdownstream/pull/252)].
- Add `scDblFinder` module for doublet detection, which reads the per-sample expected doublet rate from the optional `doublet_rate` samplesheet column or otherwise estimates it internally, by @KurayiChawatama [[#261](https://github.com/nf-core/scdownstream/pull/261)].

### `Fixed`

- Pin pandas, AnnData and scikit-learn in the affected Scanpy Conda environments to match the tested containers, by @nictru and Codex [[#450](https://github.com/nf-core/scdownstream/pull/450)].
- Pin dependencies that affect Conda version reports and Parquet snapshots, and align ARM64 builds for LIANA RankAggregate and scConcept, by @nictru and Codex [[#430](https://github.com/nf-core/scdownstream/pull/430)].
- Upgrade `nf-anndata` to 0.5.5 to fix AnnData property access on Nextflow edge, by @nictru and Codex [[#440](https://github.com/nf-core/scdownstream/pull/440)].
- Prevent module output paths from overwriting staged inputs, align stub outputs with real runs, and stage PROGENy for Cell2Cell tensor enrichment, by @nictru and Codex.
- Add GPU tests for SCimilarity annotation and embedding, by @nictru and Codex.
- Fix Conda compatibility for LIANA and EXPIMAP and align CellTypist and QC plotting dependencies with the tested containers, by @nictru and Codex [[#431](https://github.com/nf-core/scdownstream/pull/431)].
- Update the Parquet test plugin and use its built-in fingerprints for decoded Parquet snapshots, by @nictru and Codex [[#431](https://github.com/nf-core/scdownstream/pull/431)].
- Restrict pseudobulk exports and downstream analyses to genes shared by the input samples after applying sample filters, by @nictru and Codex.
- Match pretrained scANVI checkpoints to the query label column, unlabeled category, and counts layer, by @nictru and Codex.
- Record per-sample gene presence in the merged H5AD and require it to derive the gene intersection during atlas extension, by @nictru and Codex [[#425](https://github.com/nf-core/scdownstream/issues/425)].
- Pin `nf-anndata` 0.5.4 to prevent concurrent reads of partially downloaded H5AD files on S3 and update `nft-anndata` to 0.5.4, by @nictru and Codex [[#408](https://github.com/nf-core/scdownstream/pull/408)].
- Render the QC report on local scratch with Fusion so Quarto can write its project cache, by @nictru and Codex [[#407](https://github.com/nf-core/scdownstream/pull/407)].
- Skip single-cell edgePython strata without enough cells, donors or conditions for the requested reference contrast, by @nictru and Codex [[#406](https://github.com/nf-core/scdownstream/pull/406)].
- Patch `quarto/notebook` with multi-architecture Wave containers and Conda lock files for `QC_REPORT` instead of overriding the container in `conf/modules.config`, by @nictru, Codex and Gemini 4 Neon [[#405](https://github.com/nf-core/scdownstream/pull/405)].
- Set the QC report temporary directory when the task script starts so Fusion can initialise on AWS Batch, by @nictru and Codex [[#405](https://github.com/nf-core/scdownstream/pull/405)].
- Pin PyNNDescent to `0.6.0` for Scanpy Scrublet to fix approximate nearest-neighbour searches, by @nictru and Codex [[#403](https://github.com/nf-core/scdownstream/pull/403)].
- Upgrade edgePython to 0.5.1 and select and group single-cell counts before creating one float64 matrix, avoiding full-atlas loading and duplicate dense matrices, by @nictru and GPT-6.1 Sol ([#398](https://github.com/nf-core/scdownstream/issues/398)) [[#399](https://github.com/nf-core/scdownstream/pull/399)].
- Send empty CyteType visualisation arrays for inputs without embeddings, preserving existing coordinates and group labels, by @nictru and GPT-6.1 Sol [[#396](https://github.com/nf-core/scdownstream/pull/396)].
- Skip HUGO-unifier for non-human species and warn when gene symbol unification is requested, by GPT-6.1 Sol ([#389](https://github.com/nf-core/scdownstream/issues/389)) [[#390](https://github.com/nf-core/scdownstream/pull/390)].

- Update scDblFinder to 1.24.10, pin xgboost 3.4.2 and rebuild amd64 and arm64 containers to fix classifier compatibility, by @nictru and GPT-6.1 Sol [[#387](https://github.com/nf-core/scdownstream/pull/387)].
- Give `QC_REPORT` a task-local temporary directory inside its container without changing the container runtime's host temporary directory, by @nictru and GPT-6.1 Sol [[#385](https://github.com/nf-core/scdownstream/pull/385)].
- Add PyArrow to the `ADATA_EXTEND` environment so finalisation can load Arrow-backed pandas fragments, and regenerate containers and Conda lock files, by @nictru and GPT-6.1 Sol [[#385](https://github.com/nf-core/scdownstream/pull/385)].
- Correct reference mapping, donor handling, pseudobulk validation, species-specific LIANA resources, subset routing, analysis edge cases and CI gating, by @nictru and GPT-6.1 Sol [[#378](https://github.com/nf-core/scdownstream/pull/378)].
- Reject colliding and unsafe subset filenames before writing split AnnData outputs, by @nictru and GPT-6.1 Sol [[#360](https://github.com/nf-core/scdownstream/pull/360)].
- Retain the trained SCVI model across SOLO batch predictions, by @nictru and GPT-6.1 Sol [[#370](https://github.com/nf-core/scdownstream/pull/370)].
- Preserve full integration and subset identities in QC report UMAP sections, by @nictru and GPT-6.1 Sol [[#369](https://github.com/nf-core/scdownstream/pull/369)].
- Include full grouping identity in every CyteType annotation column to preserve overlapping global and subset annotations, by @nictru and GPT-6.1 Sol [[#367](https://github.com/nf-core/scdownstream/pull/367)].
- Keep CellBender correction destinations paired with their sample files after asynchronous task completion, by @nictru and GPT-6.1 Sol [[#363](https://github.com/nf-core/scdownstream/pull/363)].
- Process interleaved Scanorama batches contiguously and restore embeddings to the original cell order, by @nictru and GPT-6.1 Sol [[#368](https://github.com/nf-core/scdownstream/pull/368)].
- Use the experimental design when estimating pseudobulk edgePython dispersions, by @nictru and GPT-6.1 Sol [[#361](https://github.com/nf-core/scdownstream/pull/361)].
- Convert single-cell edgePython effect sizes from natural-log coefficients to the advertised `log2fc` units, by @nictru and GPT-6.1 Sol [[#364](https://github.com/nf-core/scdownstream/pull/364)].
- Use selected expression in `X` consistently for Scanpy marker ranking, filtering and plotting when `.raw` is present, by @nictru and GPT-6.1 Sol [[#362](https://github.com/nf-core/scdownstream/pull/362)].
- Support dense expression matrices in LIANA rank aggregation and let callers explicitly select log1p transformation in both LIANA modules, by @nictru and GPT-6.1 Sol [[#365](https://github.com/nf-core/scdownstream/pull/365)].
- Let callers explicitly select log1p transformation for Scanpy marker ranking and CELLxGENE export, by @nictru and GPT-6.1 Sol [[#365](https://github.com/nf-core/scdownstream/pull/365)].
- Calculate the top-20 QC metric with all available genes for panels below 20 genes and reject empty panels clearly, by @nictru and GPT-6.1 Sol [[#366](https://github.com/nf-core/scdownstream/pull/366)].
- Isolate reused nf-test setup processes with aliases and check initialisation diagnostics in the saved Nextflow log for compatibility with Nextflow 26.10, by @nictru and GPT-6.1 Sol [[#358](https://github.com/nf-core/scdownstream/pull/358)].
- Preserve selected analysis counts in `X`, remove the pipeline-defined `counts` layer, and use dedicated normalisation layers across feature selection and integration; avoid full AnnData copies in PCA, BBKNN and log-normalisation, by @nictru, Claude Sonnet 4.5 and GPT-6.1 Sol [[#349](https://github.com/nf-core/scdownstream/pull/349)].
- Preserve `raw_counts` and named ambient-corrected layers in both analysis modes, respect sample overrides throughout downstream analysis, retain provenance with raw fallback in mixed cohorts, require explicit raw counts in bases, and preserve uniquely named RDS assays, by @nictru and GPT-6.1 Sol [[#345](https://github.com/nf-core/scdownstream/pull/345)].
- Retain global and subset-qualified feature-selection metadata in final AnnData outputs, by @nictru, Claude Sonnet 4.5 and GPT-6.1 Sol.
- Preserve counts during log1p normalisation and populate query expression layers before extension merges, with nf-test coverage for expression layers and scVI training, by @nictru and GPT-6.1 Sol [[#337](https://github.com/nf-core/scdownstream/pull/337)].
- Pin `pandas` and `anndata` in `SCANPY_RANKGENESGROUPS`, `CYTETYPE`, and `ADATA_EXTEND` to avoid nullable-string H5AD writes; remove `allow_write_nullable_strings` opt-ins and cast remaining `StringDtype` columns to plain `object` at write boundaries by @nictru [[#310](https://github.com/nf-core/scdownstream/pull/310)].
- Pass gene symbols into edgePython DE so volcano labels use gene names instead of row indices by @nictru.
- Merge compatible annotation fragments by index, reject conflicting fragment values and distinguish subset-specific aggregated annotations, by @nictru, Claude Sonnet 4.5 and GPT-6.1 Sol.
- Deduplicate by-sample LIANA obs column selection so `context_key=condition` does not build a 2D frame and crash pandas by @nictru [[#310](https://github.com/nf-core/scdownstream/pull/310)].
- Return finite zero entropy for single-batch datasets and reject missing or unobserved batch metadata, by @nictru, Claude Sonnet 4.5 and GPT-6.1 Sol.
- Sort doublet prediction columns before writing to `obs` so nf-test snapshots are order-stable across parallel methods by @nictru [[#310](https://github.com/nf-core/scdownstream/pull/310)].
- Make by-sample LIANA subsampling context/donor-aware and drop contexts with too few cells per group before calling LIANA by @nictru.
- Reject samplesheets with duplicate `sample` names during input validation by @nictru and Claude [[#325](https://github.com/nf-core/scdownstream/pull/325)].
- Emit required HVG metadata when the requested feature limit covers all available genes, by @nictru, Claude Sonnet 4.5 and GPT-6.1 Sol.
- Use `batch_col` as `batch_key` in `SCANPY_HVGS`, which previously read an unset `ext.batch_key` and ignored batches, by @nictru and Claude [[#329](https://github.com/nf-core/scdownstream/pull/329)].
- Use the selected integration representation for t-SNE and use PCA explicitly for BBKNN, by @nictru, Claude Sonnet 4.5 and GPT-6.1 Sol.
- Wrap `--scvi_model`, `--scanvi_model` and `--mito_genes` in `file(..., checkIfExists: true)` before passing them to `path` inputs, so that relative local paths no longer abort the run with `Not a valid path value` by @nictru [[#335](https://github.com/nf-core/scdownstream/pull/335)].
