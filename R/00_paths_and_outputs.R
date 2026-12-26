# =============================================================================
# Where everything goes.
#
# OUTPUT_REGISTRY lists every file the pipeline writes: its folder (relative to
# results/), its name, how it is written, whether it is written by default, how
# important it is and what it contains. Code elsewhere refers to outputs by key
# only (save_table(deg, "deg_table")), so the results layout is defined here and
# nowhere else. The results guide and the key-results workbook are generated
# from this table at the end of a run.
#
# This file is base R only: it is sourced before any package is loaded.
# =============================================================================

# This is the first module of every run, including repeated Source calls in
# RStudio. Reset only run control, file provenance and optional validation
# results that later modules may skip; leave user settings and files intact.
PROMISE_SKIP_MODULES <- character(0)
.PROMISE_WRITTEN_FILES <- character(0)
PRIMARY_RANKING_BASIS <- "null_fdr_unavailable"
N_PASSING_NULL_FDR <- NA_integer_
weight_sensitivity <- NULL
matched_target_null <- NULL
baseline_compare <- NULL
ranked_miRNAs_families <- NULL

# ---- input-path helpers used by the START HERE settings ---------------------

# Reads a setting from the START HERE block, falling back to the built-in
# default (with a note) if that variable is missing from an older copy of it.
.promise_user_setting <- function(name, fallback) {
  if (exists(name, envir = globalenv(), inherits = FALSE)) {
    value <- get(name, envir = globalenv())
    if (length(value) == 1L && !is.null(value)) return(value)
  }
  message("Note: ", name, " is not set in the START HERE block; using \"",
          fallback, "\".")
  fallback
}

.promise_looks_absolute <- function(path) grepl("^([A-Za-z]:[\\\\/]|[\\\\/]|~)", path)

# A full path is used as given. A bare filename is looked for in its subfolder
# ("data" or "databases") and then in a few older layouts; the canonical
# location is returned when it is found nowhere, so error messages point there.
.promise_resolve_path <- function(project_dir, filename, subfolder) {
  if (length(filename) != 1L || is.na(filename) || !nzchar(filename)) return(filename)
  if (.promise_looks_absolute(filename)) return(filename)
  canonical <- file.path(project_dir, subfolder, filename)
  if (file.exists(canonical)) return(canonical)
  alternatives <- c(
    file.path(project_dir, filename),
    file.path(project_dir, "data", "raw", filename),
    file.path(project_dir, "databases", "mirna", filename),
    file.path(project_dir, "databases", "mirna", "mirdb", filename),
    file.path(project_dir, "databases", "depmap", filename)
  )
  found <- alternatives[file.exists(alternatives)]
  if (length(found) > 0L) found[1] else canonical
}
.promise_data_file <- function(project_dir, filename) .promise_resolve_path(project_dir, filename, "data")
.promise_db_file   <- function(project_dir, filename) .promise_resolve_path(project_dir, filename, "databases")

# The merged target table is built by the script, so a new one always lands in
# databases/; an existing cache from an older layout is still reused.
.promise_cache_file <- function(project_dir, filename) {
  found <- .promise_resolve_path(project_dir, filename, "databases")
  if (file.exists(found)) found else file.path(project_dir, "databases", filename)
}

# ---- the registry ------------------------------------------------------------
# writer:     csv      utils::write.csv, no row names
#             csv_rn   utils::write.csv with row names (matrices)
#             csv_flat utils::write.csv after flattening list columns
#             fwrite   data.table::fwrite after flattening list columns
#             rds / txt / png (single figure) / png_pdf (figure + PDF copy) / xlsx / special
# level:      always   always written
#             extra    written only with --save-minimal-csvs false (or --save-minimal-rds false)
# importance: 3 start here, 2 main supporting result, 1 detail / audit / diagnostic
# {A} {B}     group labels; {stem} output file stem; {x} a per-call suffix
OUTPUT_REGISTRY <- utils::read.table(sep = "|", header = TRUE, strip.white = TRUE,
  quote = "", comment.char = "", stringsAsFactors = FALSE, text = "
key | folder | file | writer | level | importance | description
ranked_mirnas | 1_key_results | ranked_miRNA_program_opposition.csv | fwrite | always | 3 | Primary ranking: every scored miRNA ordered by integrated priority (coverage), with the targeting-specificity columns specificity_z, specificity_p, specificity_q and is_program_specific. With --primary-requires-specificity TRUE, only program-specific miRNAs.
ranked_families | 1_key_results | ranked_miRNA_seed_family_collapsed.csv | fwrite | always | 3 | The same ranking with one representative per seed family (same-seed miRNAs hit largely the same targets)
null_top | 1_key_results | top_miRNAs_by_degree_matched_null.csv | fwrite | always | 3 | The miRNAs whose targets are most specifically concentrated in the group-B program (all passing the specificity cutoff, then the next best by permutation P; --null-plot-top-n, default 30), with their coverage rank. specificity_q is the BH-adjusted P of the permutation test, not the miRNA differential-expression FDR. Same miRNAs as the null figure
quick_review | 1_key_results | top_miRNA_candidate_quick_review.csv | fwrite | always | 3 | The top candidates with the columns needed to judge them at a glance
run_summary | 1_key_results | miRNA_reversal_run_summary.csv | fwrite | always | 3 | One-page summary of the run: objective, comparison, primary-ranking basis, counts, best candidate, which modules ran
key_workbook | 1_key_results | PROMISE_miR_key_results.xlsx | xlsx | always | 3 | The key tables (plus evidence tiers, scored pathways and the benchmark) in one Excel workbook
deg_table | 2_expression_signature | DEG_{B}_vs_{A}_with_rank.csv | csv | always | 2 | Differential expression for every gene; positive log2FC = higher in {B}. Also an input to the miRNA ranking
gene_signal | 2_expression_signature | gene_signal_{B}_vs_{A}.csv | csv | always | 1 | DEG table plus the scaled up/down signal used downstream
mirna_de | 2_expression_signature | miRNA_DE_{B}_vs_{A}.csv | csv | always | 2 | Differential expression of the matched miRNA-seq data
mirna_context | 2_expression_signature | miRNA_candidate_context_table_{B}_vs_{A}.csv | csv | always | 1 | miRNA differential expression with mean expression in each group
metadata_cleaned | 2_expression_signature/qc | sample_metadata_cleaned.csv | csv | always | 1 | Sample metadata as used in the analysis, after cleaning and filtering
matrix_cleaned | 2_expression_signature/qc | {x} | csv_flat | always | 1 | Expression matrix after identifier mapping and duplicate collapsing
qc_skipped_covariates | 2_expression_signature/qc | QC_skipped_covariates.csv | csv | always | 1 | Covariates left out of the design, and why
qc_cell_line_design | 2_expression_signature/qc | QC_cell_line_by_group_design_table.csv | csv_rn | always | 1 | Number of samples per cell line and group
qc_gene_id_map | 2_expression_signature/qc | QC_gene_id_mapping_table.csv | csv | always | 1 | How each input gene identifier was mapped to a gene symbol
qc_gene_id_summary | 2_expression_signature/qc | QC_gene_id_mapping_summary.csv | csv | always | 1 | Summary of gene-identifier mapping
qc_library_sizes | 2_expression_signature/qc | sample_total_signal_or_library_sizes.csv | csv | always | 1 | Library size (or total signal) per sample
qc_pca_scores | 2_expression_signature/qc | QC_PCA_sample_scores_outlier_flags.csv | csv | always | 1 | Sample PCA scores with outlier flags
qc_sample_cor | 2_expression_signature/qc | QC_sample_sample_correlation_matrix.csv | csv_rn | always | 1 | Sample-to-sample correlation matrix
qc_sample_dist | 2_expression_signature/qc | QC_sample_sample_distance_matrix.csv | csv_rn | always | 1 | Sample-to-sample distance matrix
qc_covariate_variance | 2_expression_signature/qc | QC_covariate_variance_explained_top_PCs.csv | csv | always | 1 | Variance in the top PCs explained by group and by each covariate
qc_lfc_sign_summary | 2_expression_signature/qc | QC_raw_vs_shrunk_LFC_sign_concordance_summary.csv | csv | always | 1 | Agreement between raw and shrunken log2 fold-change signs
qc_lfc_sign_discordant | 2_expression_signature/qc | QC_raw_vs_shrunk_LFC_sign_discordant_genes.csv | csv | always | 1 | Genes whose raw and shrunken fold changes disagree in sign
pathway_signature_summary | 3_pathway_programs | pathway_signature_summary_{B}_vs_{A}.csv | csv | always | 3 | The final pathway signature: representative programs with confidence class, drivers and leave-one-out stability
pathway_universe | 3_pathway_programs/gsea | msigdb_full_universe_catalog_v11.csv | csv | always | 1 | Every gene set tested, with its collection and cancer-relevance label
gsea_full | 3_pathway_programs/gsea | fgseaMultilevel_FULL_universe_all_collections_{B}_vs_{A}.csv | csv_flat | always | 2 | GSEA results for every tested pathway (FDR within each collection). Also an input to the miRNA ranking
gsea_cancer | 3_pathway_programs/gsea | fgseaMultilevel_cancer_relevant_pathways_{B}_vs_{A}.csv | csv_flat | always | 2 | GSEA results for the cancer-relevant pathways only
gsea_activated | 3_pathway_programs/gsea | pathways_enriched_in_{B}_fgsea.csv | csv_flat | always | 2 | Cancer-relevant pathways significantly enriched in {B} (NES > 0)
gsea_suppressed | 3_pathway_programs/gsea | pathways_enriched_in_{A}_fgsea.csv | csv_flat | always | 2 | Cancer-relevant pathways significantly enriched in {A} (NES < 0)
gsea_sensitivity | 3_pathway_programs/gsea | fgseaMultilevel_sensitivity_{x}_{B}_vs_{A}.csv | csv_flat | always | 1 | GSEA rerun with the alternative gene-ranking statistic (sensitivity check)
pathway_direction_summary | 3_pathway_programs/gsea | pathway_direction_summary_{B}_vs_{A}.csv | csv | always | 1 | Number and strength of significant pathways in each direction
key_biology_report | 3_pathway_programs/gsea | key_biology_pathway_level_report_{B}_vs_{A}.csv | csv_flat | always | 1 | All pathways grouped by biological theme (p53, cell cycle, DNA repair and so on)
key_biology_significant | 3_pathway_programs/gsea | key_biology_significant_pathways_{B}_vs_{A}.csv | csv_flat | always | 2 | Significant pathways grouped by biological theme
jaccard_matrix | 3_pathway_programs/redundancy | leading_edge_jaccard_matrix_{x}_{B}_vs_{A}.csv | csv_rn | always | 1 | Leading-edge overlap between significant pathways, used to merge redundant ones
redundancy_clusters | 3_pathway_programs/redundancy | pathway_redundancy_clusters_{B}_vs_{A}.csv | csv | extra | 1 | Cluster membership of every significant pathway
redundancy_summary | 3_pathway_programs/redundancy | pathway_redundancy_cluster_summary_{B}_vs_{A}.csv | csv | always | 1 | One row per cluster of redundant pathways
representative_pathways | 3_pathway_programs/redundancy | representative_nonredundant_pathways_{B}_vs_{A}.csv | csv | always | 2 | One representative pathway per cluster; the programs the miRNAs are scored against
le_long_all | 3_pathway_programs/leading_edge | leading_edge_gene_pathway_long_all_significant_{B}_vs_{A}.csv | csv | always | 1 | Leading-edge genes of every significant pathway, one row per gene and pathway
le_long | 3_pathway_programs/leading_edge | leading_edge_gene_pathway_long_{B}_vs_{A}.csv | csv | always | 1 | Leading-edge genes of the representative pathways. Also an input to the miRNA ranking
le_gene_summary | 3_pathway_programs/leading_edge | leading_edge_gene_summary_{B}_vs_{A}.csv | csv | always | 2 | Genes that recur in the leading edge of many programs
tf_regulator_annotation | 3_pathway_programs/leading_edge | tf_regulator_annotation_{B}_vs_{A}.csv | csv | extra | 1 | Transcription-factor and chromatin-regulator list used for annotation
tf_activity | 3_pathway_programs/tf_activity | dorothea_decoupler_tf_activity_{B}_vs_{A}.csv | csv_flat | always | 2 | Inferred transcription-factor activity (DoRothEA regulons, VIPER)
tf_influence | 3_pathway_programs/tf_activity | tf_influence_regulon_coverage_{B}_vs_{A}.csv | csv_flat | always | 2 | TF activity with regulon coverage of the up-regulated genes; defines the inferred active regulators
tf_audit | 3_pathway_programs/tf_activity | active_TF_driver_and_extreme_score_audit_{B}_vs_{A}.csv | csv_flat | always | 1 | Inferred active regulators and extreme-score TFs, for manual review
ssgsea_scores | 3_pathway_programs/pathway_activity | sample_level_pathway_activity_{B}_vs_{A}.csv | csv_rn | always | 1 | ssGSEA pathway activity score for every sample
ssgsea_diff | 3_pathway_programs/pathway_activity | differential_pathway_activity_{B}_vs_{A}.csv | csv | always | 1 | limma comparison of sample-level pathway activity
ssgsea_concordance | 3_pathway_programs/pathway_activity | pathway_activity_fgsea_ssgsea_concordance_{B}_vs_{A}.csv | csv | always | 1 | Whether the GSEA direction and the sample-level activity agree
pathways_used_for_scoring | 4_mirna_scoring/scoring_inputs | pathways_used_for_scoring.csv | fwrite | always | 2 | Programs the miRNAs were scored against (enriched in {B}) and penalized for (enriched in {A}), with their weights
diag_no_targetable | 4_mirna_scoring/scoring_inputs | diagnostic_no_targetable_upregulated_genes.csv | fwrite | always | 1 | Written only when no gene of a program enriched in {B} could be targeted; explains why
mirna_expression_context | 4_mirna_scoring/scoring_inputs | miRNA_expression_DE_context.csv | fwrite | always | 2 | miRNA differential expression as used in the ranking (shrunken log2FC, abundance floor, loss score)
tf_tier_audit | 4_mirna_scoring/scoring_inputs | active_tf_gene_tier_audit.csv | fwrite | always | 1 | Which inferred active TFs earned the regulator gene tier, and why the others did not
tier_mass_share | 4_mirna_scoring/scoring_inputs | gene_tier_axis_mass_share.csv | fwrite | always | 1 | Share of the program-opposition axis carried by each gene tier
gene_tier_assignment | 4_mirna_scoring/scoring_inputs | gene_tier_assignment.csv | fwrite | always | 2 | Tier and weight of every gene a miRNA can be credited for repressing
ranking_unfiltered | 4_mirna_scoring/all_miRNAs | miRNA_ranking_UNFILTERED_no_null_fdr_gate.csv | fwrite | always | 2 | Every scorable miRNA with its null-test status. Same rows as the main ranking unless --primary-requires-specificity TRUE filters the main ranking.
seed_family_assignments | 4_mirna_scoring/all_miRNAs | miRNA_seed_family_assignments.csv | fwrite | always | 1 | Seed family of each ranked miRNA
evidence_tiers | 4_mirna_scoring/all_miRNAs | miRNA_candidate_evidence_tiers.csv | fwrite | always | 2 | Evidence tier (A to D) of each ranked miRNA
depmap_gene_effect | 4_mirna_scoring/all_miRNAs | depmap_gene_effect_summary.csv | fwrite | always | 1 | DepMap dependency and essentiality per gene for the selected lineage
depmap_mirna | 4_mirna_scoring/all_miRNAs | miRNA_depmap_dependency_and_liability.csv | fwrite | always | 1 | Fraction of each miRNA's targets that are dependencies or common-essential genes
top_pathway_targets | 4_mirna_scoring/top_candidates | top_miRNA_pathway_targets.csv | fwrite | always | 2 | For each top candidate, the programs enriched in {B} it targets and through which genes
top_target_genes | 4_mirna_scoring/top_candidates | top_miRNA_target_genes.csv | fwrite | always | 2 | For each top candidate, every gene it targets in a program enriched in {B}
top_target_gene_reversal | 4_mirna_scoring/top_candidates | top_miRNA_target_gene_reversal_table.csv | fwrite | always | 1 | Up-regulated genes most often targeted by the top candidates (data behind Fig 6)
module_coverage | 4_mirna_scoring/top_candidates | miRNA_program_module_coverage.csv | fwrite | always | 1 | Top candidates' targeting summarised by biological module (data behind Fig 7 dot plot)
evidence_matrix | 4_mirna_scoring/top_candidates | top_miRNA_candidate_evidence_matrix.csv | fwrite | always | 1 | Score components of the top candidates side by side
summary_cards | 4_mirna_scoring/top_candidates | top_miRNA_candidate_summary_cards.csv | fwrite | always | 1 | Compact profile of the top candidates (data behind Fig 9)
tf_targeting_top | 4_mirna_scoring/top_candidates | top_overall_miRNA_active_TF_targeting.csv | fwrite | always | 1 | Active-TF targeting by the top candidates (data behind Fig 9B)
tf_targeting_pairs | 4_mirna_scoring/top_candidates | top_overall_miRNA_active_TF_pairwise_contributions.csv | fwrite | always | 1 | miRNA-TF pairs behind Fig 9B
combinations | 4_mirna_scoring/top_candidates | miRNA_combination_candidates.csv | fwrite | always | 1 | Pairs of top candidates with largely non-overlapping targets
seed_redundancy_top | 4_mirna_scoring/top_candidates | seed_family_redundancy_top_candidates.csv | fwrite | always | 1 | Top candidates that share a seed family (data behind Fig 13)
ml_selected | 5_robustness_validation/signature | ML_selected_pathways_{B}_vs_{A}.csv | csv | always | 1 | Pathways selected by the exploratory elastic-net classifier
ml_predictions | 5_robustness_validation/signature | ML_sample_predictions_{B}_vs_{A}.csv | csv | extra | 1 | Classifier prediction for each sample
ml_summary | 5_robustness_validation/signature | ML_summary_{B}_vs_{A}.csv | csv | always | 1 | Exploratory classifier summary (apparent AUC; not a validated predictor)
ml_nested_predictions | 5_robustness_validation/signature | ML_nested_LOO_predictions_{B}_vs_{A}.csv | csv | extra | 1 | Nested leave-one-out predictions
ml_nested_summary | 5_robustness_validation/signature | ML_nested_LOO_summary_{B}_vs_{A}.csv | csv | always | 1 | Nested leave-one-out classifier performance
ml_nested_features_all | 5_robustness_validation/signature | ML_nested_LOO_selected_features_all_splits_{B}_vs_{A}.csv | csv | extra | 1 | Features selected in every nested split
ml_nested_feature_stability | 5_robustness_validation/signature | ML_nested_LOO_feature_stability_{B}_vs_{A}.csv | csv | always | 1 | How often each pathway was selected across nested splits
bootstrap_all | 5_robustness_validation/signature | bootstrap_selected_pathways_all_iterations_{B}_vs_{A}.csv | csv | extra | 1 | Pathways selected in each bootstrap iteration
bootstrap_stability | 5_robustness_validation/signature | bootstrap_pathway_selection_stability_{B}_vs_{A}.csv | csv | always | 1 | Bootstrap selection frequency of each pathway
loo_skip_log | 5_robustness_validation/signature | LOO_skipped_iterations_log_{B}_vs_{A}.csv | csv | always | 1 | Leave-one-out iterations that could not be run, and why
loo_de_all | 5_robustness_validation/signature | LOO_DE_all_iterations_{B}_vs_{A}.csv | csv | extra | 1 | Differential expression from every leave-one-out fold
loo_gene_stability | 5_robustness_validation/signature | LOO_gene_signature_stability_summary_{B}_vs_{A}.csv | csv | always | 2 | How stable each gene's call is when one sample is removed
loo_pathway_all | 5_robustness_validation/signature | LOO_pathway_fgsea_all_iterations_{B}_vs_{A}.csv | csv | always | 1 | GSEA from every leave-one-out fold
loo_fold_quality | 5_robustness_validation/signature | LOO_pathway_fold_level_DE_quality_{B}_vs_{A}.csv | csv | always | 1 | Number of differentially expressed genes in each leave-one-out fold
loo_pathway_stability | 5_robustness_validation/signature | LOO_pathway_signature_stability_summary_{B}_vs_{A}.csv | csv | always | 2 | How stable each pathway is when one sample is removed
fig_specificity_diagnostics | 6_figures/5_robustness/specificity | {x} | png_pdf | always | 2 | Targeting specificity plot
specificity_diagnostic_csv | 5_robustness_validation/ranking/specificity | {x}.csv | fwrite | always | 1 | Targeting specificity tables and checksums
specificity_diagnostic_session | 5_robustness_validation/ranking/specificity | sessionInfo.txt | txt | always | 1 | Targeting specificity software environment
fig_robustness_diagnostics | 6_figures/5_robustness/robustness | {x} | png_pdf | always | 2 | Ranking robustness plot
robustness_diagnostic_csv | 5_robustness_validation/ranking/robustness | {x}.csv | fwrite | always | 1 | Ranking robustness tables and checksums
robustness_diagnostic_session | 5_robustness_validation/ranking/robustness | sessionInfo.txt | txt | always | 1 | Ranking robustness software environment
fig_comparison_diagnostics | 6_figures/5_robustness/comparison | {x} | png_pdf | always | 2 | Individual ranking comparison and sensitivity plots
comparison_diagnostic_csv | 5_robustness_validation/ranking/comparison | {x}.csv | fwrite | always | 1 | Method comparisons, rank changes and checksums
comparison_diagnostic_session | 5_robustness_validation/ranking/comparison | sessionInfo.txt | txt | always | 1 | Ranking comparison software environment
null_model | 5_robustness_validation/ranking | miRNA_matched_target_set_null_model.csv | fwrite | always | 2 | Degree-matched random gene-label null: z score, empirical P and FDR for each miRNA, plus the uniform-null z for comparison
null_degree_bins | 5_robustness_validation/ranking | miRNA_matched_null_degree_bins.csv | fwrite | always | 1 | Target-degree bins used by the matched null: genes, degree range and program-score summary per bin
null_resolution | 5_robustness_validation/ranking | miRNA_matched_null_resolution.csv | fwrite | always | 2 | Null background, hypothesis family, permutation budget, attainable P value and discovery counts
weight_sens_summary | 5_robustness_validation/ranking | miRNA_random_weight_rank_stability_summary.csv | fwrite | always | 2 | Rank stability when the score weights are randomly perturbed
weight_sens_top_iter | 5_robustness_validation/ranking | miRNA_random_weight_rank_stability_top_iterations.csv | fwrite | always | 1 | Per-iteration ranks of the leading candidates under weight perturbation
resource_sens_summary | 5_robustness_validation/ranking | miRNA_target_resource_sensitivity_summary.csv | fwrite | always | 2 | Whether each top candidate holds up when the ranking is redone on interactions supported by each database or evidence class (merged weights)
resource_sens_wide | 5_robustness_validation/ranking | miRNA_target_resource_sensitivity_topk_ranks_wide.csv | fwrite | always | 1 | Rank of each top candidate under each target-database subset
resource_sens_long | 5_robustness_validation/ranking | miRNA_target_resource_sensitivity_topk_detail.csv | fwrite | always | 2 | Per-resource ranks, denominators and availability for leading candidates
component_ablation_summary | 5_robustness_validation/ranking | miRNA_score_component_ablation_summary.csv | fwrite | always | 2 | Ranking agreement after omitting individual components on a fixed candidate universe
component_ablation_ranks | 5_robustness_validation/ranking | miRNA_score_component_ablation_ranks.csv | fwrite | always | 2 | Candidate scores and ranks for component-removal analyses
benchmark | 5_robustness_validation/ranking | miRNA_gold_standard_benchmark.csv | fwrite | always | 2 | Recovery of literature-curated miRNAs (AUROC, average precision, precision at k)
benchmark_paired | 5_robustness_validation/ranking | miRNA_benchmark_paired_bootstrap.csv | fwrite | always | 2 | PROMISE-miR minus the hypergeometric baseline, with bootstrap intervals
rank_recovery | 5_robustness_validation/ranking | gold_standard_miRNA_rank_recovery.csv | fwrite | always | 1 | Rank of each curated miRNA under each method
baseline_compare | 5_robustness_validation/ranking | miRNA_baseline_ranking_comparison.csv | fwrite | always | 1 | PROMISE-miR ranks next to two simple baselines (miRNA log2FC; hypergeometric target enrichment)
baseline_summary | 5_robustness_validation/ranking | miRNA_baseline_ranking_summary.csv | fwrite | always | 1 | Agreement between PROMISE-miR and the baselines
score_component_cor | 5_robustness_validation/ranking | miRNA_score_component_spearman_correlation.csv | fwrite | always | 1 | Correlation between score components (shows which components drive the ranking)
regulator_source_sensitivity | 5_robustness_validation/ranking | regulator_targeting_source_sensitivity_all_vs_miRTarBase.csv | fwrite | always | 1 | Active-TF targeting scored with all target sources versus miRTarBase only
score_selfcheck | 5_robustness_validation/ranking | scoring_function_selfcheck.csv | fwrite | always | 1 | Confirms that the reusable scoring function reproduces the main ranking exactly
fig_qc_library | 6_figures/1_qc | QC_sample_total_signal_barplot.png | png | always | 1 | Library size per sample
fig_qc_pca | 6_figures/1_qc | QC_PCA.png | png | always | 2 | Sample PCA before differential expression (check for outliers and mislabelled samples)
fig_qc_cor | 6_figures/1_qc | QC_sample_correlation_heatmap.png | png | always | 1 | Sample-to-sample correlation
fig_qc_dist | 6_figures/1_qc | QC_sample_distance_heatmap.png | png | always | 1 | Sample-to-sample distance
fig_qc_dispersion | 6_figures/1_qc | QC_DESeq2_dispersion_plot.png | png | always | 1 | DESeq2 dispersion estimates
fig_volcano | 6_figures/2_expression | manuscript_volcano_capped_{B}_vs_{A}.png | png | always | 2 | Volcano plot of differential expression
fig_deg_heatmap | 6_figures/2_expression | manuscript_top40_DEG_heatmap_{B}_vs_{A}.png | png | always | 2 | Heatmap of the top differentially expressed genes
fig_nes_dotplot | 6_figures/3_pathways | manuscript_cancer_pathway_NES_dotplot_{B}_vs_{A}.png | png | always | 2 | Top cancer-relevant pathways enriched in {B} and in {A}
fig_representative | 6_figures/3_pathways | nonredundant_representative_pathways_{B}_vs_{A}.png | png | always | 2 | Representative (non-redundant) pathway programs
fig_activated_nes | 6_figures/3_pathways | fgsea_enriched_in_{B}_NES.png | png | always | 1 | Pathways enriched in {B}, ranked by NES
fig_suppressed_nes | 6_figures/3_pathways | fgsea_enriched_in_{A}_NES.png | png | always | 1 | Pathways enriched in {A}, ranked by NES
fig_selection_score | 6_figures/3_pathways | pathway_selection_score_{B}.png | png | always | 1 | Pathway weights used in miRNA scoring (a weighting, not an enrichment statistic)
fig_core_le | 6_figures/3_pathways | core_leading_edge_genes_{B}_vs_{A}.png | png | always | 1 | Genes recurring in many leading edges
fig_pathway_pca | 6_figures/3_pathways | pathway_activity_PCA_{B}_vs_{A}.png | png | always | 1 | PCA on sample-level pathway activity
fig_pathway_heatmap | 6_figures/3_pathways | pathway_activity_heatmap_{B}_vs_{A}.png | png | always | 1 | Heatmap of sample-level pathway activity
fig_tf_activity | 6_figures/3_pathways | Fig6B_TF_activity.png | png | always | 2 | Inferred transcription-factor activity in {B}
fig1 | 6_figures/4_mirna_ranking | Fig1_top_miRNA_integrated_priority | png_pdf | always | 3 | Top miRNA candidates by integrated priority; asterisk marks degree-matched null support
fig2 | 6_figures/4_mirna_ranking | Fig2_miRNA_reversal_vs_expression_loss | png_pdf | always | 2 | Program opposition versus endogenous miRNA loss
fig3 | 6_figures/4_mirna_ranking | Fig3_top_miRNA_pathway_target_heatmap | png_pdf | always | 2 | Programs targeted by the top candidates
fig4 | 6_figures/4_mirna_ranking | Fig4_top_miRNA_score_component_heatmap | png_pdf | always | 2 | Score components of the top candidates
fig5 | 6_figures/4_mirna_ranking | Fig5_miRNA_expression_volcano | png_pdf | always | 2 | Matched miRNA expression volcano
fig6 | 6_figures/4_mirna_ranking | Fig6_top_miRNA_target_gene_reversal_heatmap.png | png | always | 2 | Expression of the up-regulated genes targeted by the top candidates
fig7_cor | 6_figures/4_mirna_ranking | Fig7_miRNA_score_component_correlation | png_pdf | always | 1 | Correlation between score components
fig7_module | 6_figures/4_mirna_ranking | Fig7_miRNA_cancer_module_coverage_dotplot | png_pdf | always | 1 | Biological modules targeted by the top candidates
fig8 | 6_figures/4_mirna_ranking | Fig8_top_miRNA_candidate_benefit_liability | png_pdf | always | 2 | Benefit versus liability profile of the top candidates
fig9_heatmap | 6_figures/4_mirna_ranking | Fig9_top_miRNA_candidate_profiles_heatmap | png_pdf | always | 2 | Candidate profiles (heatmap)
fig9_lollipop | 6_figures/4_mirna_ranking | Fig9_top_miRNA_candidate_profiles_lollipop | png_pdf | always | 1 | Candidate profiles (lollipop)
fig9b | 6_figures/4_mirna_ranking | Fig9B_miRNA_active_TF_targeting | png_pdf | always | 1 | Which top candidates target inferred active TFs (these TFs carry the highest gene tier in the score)
fig10_depmap | 6_figures/4_mirna_ranking | Fig10_miRNA_depmap_dependency_liability | png_pdf | always | 1 | DepMap dependency and essential-target burden of the top candidates
fig10_sankey | 6_figures/4_mirna_ranking | Fig10_reversal_sankey_{x} | png_pdf | always | 2 | miRNA to target gene to program flow for the leading candidate(s)
fig11 | 6_figures/4_mirna_ranking | Fig11_baseline_ranking_comparison | png_pdf | always | 1 | PROMISE-miR ranks versus the hypergeometric baseline
fig12 | 6_figures/4_mirna_ranking | Fig12_gold_standard_benchmark_AUROC | png_pdf | always | 2 | Recovery of literature-curated miRNAs
fig13 | 6_figures/4_mirna_ranking | Fig13_seed_family_redundancy | png_pdf | always | 1 | Top candidates that share a seed family
figs_weight | 6_figures/4_mirna_ranking | FigS_miRNA_random_weight_rank_stability | png_pdf | always | 1 | Rank stability under weight perturbation
figs_null | 6_figures/4_mirna_ranking | FigS_miRNA_matched_target_null_zscore | png_pdf | always | 1 | Matched-target null z scores
figs_combination | 6_figures/4_mirna_ranking | FigS_miRNA_combination_independence_{B} | png_pdf | always | 1 | Target independence between the top candidates
fig_ml_coef | 6_figures/5_robustness | ML_selected_pathway_coefficients_{B}_vs_{A}.png | png | always | 1 | Exploratory classifier coefficients
fig_bootstrap | 6_figures/5_robustness | bootstrap_pathway_stability_{B}_vs_{A}.png | png | always | 1 | Bootstrap pathway-selection stability
fig_loo_genes | 6_figures/5_robustness | LOO_gene_signature_stability_{B}_vs_{A}.png | png | always | 1 | Leave-one-out stability of the gene signature
run_log | 7_run_record | PROMISE_miR_run.log | special | always | 1 | Complete console log of the run, including every warning
run_parameters | 7_run_record | PROMISE_miR_run_parameters.tsv | special | always | 2 | Every setting used in the run and whether it came from the command line or the defaults
package_versions | 7_run_record | PROMISE_miR_package_versions.csv | csv | always | 1 | Version of every R package loaded during the run
run_manifest | 7_run_record | run_manifest.csv | fwrite | always | 1 | Input files used, with sizes, dates and SHA-256 checksums
run_sessioninfo | 7_run_record | run_sessionInfo.txt | txt | always | 1 | R session information
analysis_notes | 7_run_record | analysis_notes_{stem}_{B}_vs_{A}.txt | txt | always | 1 | How the signature analysis was configured and how to read it
dds_rds | 7_run_record/objects | DESeq2_dds_{B}_vs_{A}.rds | rds | always | 1 | DESeq2 object from the main differential-expression fit
limma_rds | 7_run_record/objects | limma_fit_{B}_vs_{A}.rds | rds | always | 1 | limma fit (normalized-expression input only)
ml_model_rds | 7_run_record/objects | ML_glmnet_model_{B}_vs_{A}.rds | rds | extra | 1 | Fitted elastic-net model
signature_rds | 7_run_record/objects | context_signature_summary_{stem}_{B}_vs_{A}.rds | rds | always | 1 | All main signature (Part 2) tables in one R object
final_rds | 7_run_record/objects | miRNA_reversal_final_manuscript_object.rds | rds | always | 1 | All main ranking tables and score settings in one R object
")

# ---- path resolution -----------------------------------------------------------

output_spec <- function(key) {
  i <- match(key, OUTPUT_REGISTRY$key)
  if (is.na(i)) stop("Unknown output key: ", key, call. = FALSE)
  OUTPUT_REGISTRY[i, , drop = FALSE]
}

# {A}/{B}/{stem} default to the run's globals; pass them explicitly when the
# globals do not exist yet (command-line defaults are resolved before they do).
.fill_template <- function(template, suffix = "", A = NULL, B = NULL, stem = NULL) {
  pick <- function(value, global) {
    if (!is.null(value)) return(value)
    get0(global, envir = globalenv(), ifnotfound = paste0("<", global, ">"))
  }
  out <- template
  if (grepl("{A}", out, fixed = TRUE)) out <- gsub("{A}", pick(A, "GROUP_A"), out, fixed = TRUE)
  if (grepl("{B}", out, fixed = TRUE)) out <- gsub("{B}", pick(B, "GROUP_B"), out, fixed = TRUE)
  if (grepl("{stem}", out, fixed = TRUE)) out <- gsub("{stem}", pick(stem, "PIPELINE_VERSION_FILE"), out, fixed = TRUE)
  gsub("{x}", suffix, out, fixed = TRUE)
}

output_path <- function(key, suffix = "", root = RESULTS_DIR, ...) {
  s <- output_spec(key)
  file.path(root, s$folder, .fill_template(s$file, suffix = suffix, ...))
}

# Every file written in this run is recorded, so the results guide and the
# key-results workbook describe this run only, even in a reused folder.
record_output <- function(path) {
  done <- get0(".PROMISE_WRITTEN_FILES", envir = globalenv(), ifnotfound = character(0))
  assign(".PROMISE_WRITTEN_FILES", unique(c(done, normalizePath(path, mustWork = FALSE))),
         envir = globalenv())
  invisible(path)
}
written_this_run <- function(path) {
  normalizePath(path, mustWork = FALSE) %in%
    get0(".PROMISE_WRITTEN_FILES", envir = globalenv(), ifnotfound = character(0))
}

# Path for a figure written by ggsave(), pheatmap() or png(); creates the folder.
figure_path <- function(key, suffix = "") {
  path <- output_path(key, suffix = suffix)
  if (identical(output_spec(key)$writer, "png_pdf")) path <- paste0(path, ".png")
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  record_output(path)
}

# ---- writers -----------------------------------------------------------------

# Flattens list-, matrix- and data-frame columns to text so any table can be
# written to CSV.
collapse_csv_cell <- function(x) {
  if (length(x) == 0) return(NA_character_)
  y <- tryCatch(as.character(unlist(x, recursive = TRUE, use.names = FALSE)),
                error = function(e) as.character(x))
  y <- y[!is.na(y) & y != ""]
  if (length(y) == 0) return(NA_character_)
  paste(unique(y), collapse = ";")
}

sanitize_for_csv <- function(df) {
  if (!is.data.frame(df)) df <- as.data.frame(df, stringsAsFactors = FALSE)
  df2 <- df
  n <- nrow(df2)
  for (nm in names(df2)) {
    col <- df2[[nm]]
    if (is.data.frame(col)) {
      df2[[nm]] <- vapply(seq_len(n), function(i) collapse_csv_cell(col[i, , drop = FALSE]), character(1))
    } else if (is.matrix(col) || is.array(col)) {
      mat <- as.matrix(col)
      df2[[nm]] <- if (nrow(mat) == n) {
        vapply(seq_len(n), function(i) collapse_csv_cell(mat[i, , drop = TRUE]), character(1))
      } else rep(collapse_csv_cell(mat), n)
    } else if (is.list(col)) {
      df2[[nm]] <- if (length(col) == n) vapply(col, collapse_csv_cell, character(1)) else rep(collapse_csv_cell(col), n)
    } else if (length(col) != n) {
      df2[[nm]] <- if (length(col) == 1) rep(col, n) else
        vapply(seq_len(n), function(i) collapse_csv_cell(col[i]), character(1))
    }
  }
  as.data.frame(df2, stringsAsFactors = FALSE)
}

.skip_extra <- function(spec, path, kind) {
  minimal <- if (identical(kind, "RDS")) SAVE_MINIMAL_RDS else SAVE_MINIMAL_CSVS
  if (identical(spec$level, "extra") && isTRUE(minimal)) {
    message("Skipped non-core ", kind, ": ", basename(path))
    return(TRUE)
  }
  FALSE
}

save_table <- function(x, key, suffix = "", ...) {
  s <- output_spec(key)
  path <- output_path(key, suffix = suffix, ...)
  if (.skip_extra(s, path, "CSV")) return(invisible(NULL))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  switch(s$writer,
    csv      = utils::write.csv(x, path, row.names = FALSE),
    csv_rn   = utils::write.csv(x, path),
    csv_flat = utils::write.csv(sanitize_for_csv(x), path, row.names = FALSE),
    fwrite   = data.table::fwrite(sanitize_for_csv(x), path),
    stop("save_table() cannot write '", key, "' (writer ", s$writer, ")", call. = FALSE)
  )
  record_output(path)
}

save_object <- function(x, key) {
  s <- output_spec(key)
  path <- output_path(key)
  if (.skip_extra(s, path, "RDS")) return(invisible(NULL))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  base::saveRDS(x, path)
  record_output(path)
}

save_text <- function(lines, key) {
  path <- output_path(key)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(lines, path)
  record_output(path)
}

# Ranking figures: PNG, plus a vector PDF copy in a pdf/ subfolder.
save_pub_plot <- function(plot, key, width, height, suffix = "") {
  width  <- width * CLI$PLOT_WIDTH_SCALE
  height <- height * CLI$PLOT_HEIGHT_SCALE
  png_file <- figure_path(key, suffix)
  ggplot2::ggsave(filename = png_file, plot = plot, width = width, height = height,
                  dpi = FIG_DPI, bg = "white")
  if (isTRUE(SAVE_PDF)) {
    pdf_file <- file.path(dirname(png_file), "pdf", sub("\\.png$", ".pdf", basename(png_file)))
    dir.create(dirname(pdf_file), recursive = TRUE, showWarnings = FALSE)
    ggplot2::ggsave(filename = pdf_file, plot = plot, width = width, height = height, bg = "white")
    record_output(pdf_file)
  }
  invisible(png_file)
}

# Writes a pheatmap at the run's own resolution and typography.
#
# pheatmap's filename= path opens its PNG device at a hard-coded 300 dpi, so
# every heatmap in the pipeline was written at half the resolution of the
# ggplot figures around it. Rendering with silent = TRUE and drawing the
# returned gtable onto a device we open ourselves puts FIG_DPI back in charge
# and gives the PDF copy the other figures already get.
#
# bold_rows = TRUE is for heatmaps whose rows are gene symbols; see
# bold_heatmap_labels() in 03_helpers.R for why that needs plotmath.
save_pub_heatmap <- function(mat, key, width, height, suffix = "",
                             bold_rows = FALSE, ...) {
  args <- list(...)
  pick <- function(name, setting, fallback) {
    if (!is.null(args[[name]])) return(args[[name]])
    get0(setting, ifnotfound = fallback)
  }
  args$fontsize     <- pick("fontsize",     "FIG_HEATMAP_BASE_SIZE", 11)
  args$fontsize_row <- pick("fontsize_row", "FIG_HEATMAP_ROW_SIZE",  10)
  args$fontsize_col <- pick("fontsize_col", "FIG_HEATMAP_COL_SIZE",  11)
  # A heatmap row is a fixed slice of the canvas, so a label wrapped onto two
  # lines overflows into its neighbours and the names overprint. Upstream
  # cleaners wrap pathway names for ggplot axes, where ggplot grows the panel
  # to fit; here the newline has to come back out and long names are truncated
  # instead, which keeps exactly one line per row.
  flatten_labels <- function(x, width = 46) {
    x <- gsub("[\r\n]+", " ", as.character(x))
    x <- gsub("[ ]{2,}", " ", x)
    long <- !is.na(x) & nchar(x) > width
    x[long] <- paste0(substr(x[long], 1, width - 1), "\u2026")
    x
  }
  if (is.null(args$labels_row)) {
    args$labels_row <- flatten_labels(rownames(mat))
  } else {
    args$labels_row <- flatten_labels(args$labels_row)
  }
  if (!is.null(args$labels_col)) args$labels_col <- flatten_labels(args$labels_col, width = 32)
  if (isTRUE(bold_rows)) {
    args$labels_row <- bold_heatmap_labels(args$labels_row)
  }

  width  <- width  * CLI$PLOT_WIDTH_SCALE
  height <- height * CLI$PLOT_HEIGHT_SCALE

  # silent = TRUE still opens a device on some pheatmap versions; send that
  # stray page to a null PDF rather than into the file we are about to write.
  grDevices::pdf(NULL)
  on.exit(if (grDevices::dev.cur() > 1L) grDevices::dev.off(), add = TRUE)
  ph <- do.call(pheatmap::pheatmap, c(list(mat), args, list(silent = TRUE)))
  grDevices::dev.off()
  on.exit()

  draw_to <- function(open_device, file) {
    open_device(file)
    on.exit(grDevices::dev.off(), add = TRUE)
    grid::grid.newpage()
    grid::grid.draw(ph$gtable)
  }

  png_file <- figure_path(key, suffix)
  draw_to(function(f) grDevices::png(f, width = width, height = height,
                                     units = "in", res = FIG_DPI, bg = "white"),
          png_file)

  if (isTRUE(SAVE_PDF)) {
    pdf_file <- file.path(dirname(png_file), "pdf",
                          sub("\\.png$", ".pdf", basename(png_file)))
    dir.create(dirname(pdf_file), recursive = TRUE, showWarnings = FALSE)
    draw_to(function(f) grDevices::pdf(f, width = width, height = height, bg = "white"),
            pdf_file)
    record_output(pdf_file)
  }
  invisible(png_file)
}

# ---- end-of-run guide and workbook -------------------------------------------

# Matches every file under results/ to its registry entry and writes a
# plain-language map of the folder, most important files first.
write_results_guide <- function(root = RESULTS_DIR) {
  files <- list.files(root, recursive = TRUE)
  files <- files[!grepl("^README", files)]
  # Files left in the folder by an earlier run are listed separately at the end.
  stale <- files[!written_this_run(file.path(root, files))]
  files <- setdiff(files, stale)
  reg <- OUTPUT_REGISTRY
  reg <- reg[order(grepl("{x}", reg$file, fixed = TRUE)), ]   # exact names before wildcards
  rx <- vapply(seq_len(nrow(reg)), function(i) {
    f <- gsub("([.()\\[\\]+^$])", "\\\\\\1", .fill_template(reg$file[i], suffix = "\u0001"))
    f <- gsub("\u0001", ".*", f, fixed = TRUE)
    if (reg$writer[i] == "png_pdf") f <- paste0("(pdf/)?", f, "\\.(png|pdf)")
    paste0("^", gsub(".", "\\.", reg$folder[i], fixed = TRUE), "/", f, "$")
  }, character(1))
  hit <- vapply(files, function(f) { m <- which(vapply(rx, grepl, logical(1), x = f)); if (length(m)) m[1] else NA_integer_ }, integer(1))
  stars <- c("1" = "detail", "2" = "supporting", "3" = "START HERE")
  desc <- function(i) gsub("{B}", get0("GROUP_B", ifnotfound = "group B"),
                           gsub("{A}", get0("GROUP_A", ifnotfound = "group A"), reg$description[i], fixed = TRUE), fixed = TRUE)
  tbl <- data.frame(file = files, folder = dirname(files),
                    importance = ifelse(is.na(hit), 1L, reg$importance[hit]),
                    what = ifelse(is.na(hit), "", vapply(hit, function(i) if (is.na(i)) "" else desc(i), character(1))),
                    stringsAsFactors = FALSE)
  tbl <- tbl[order(tbl$folder, -tbl$importance, tbl$file), ]
  out <- c(
    "# PROMISE-miR results guide",
    "",
    paste0("Comparison: **", get0("GROUP_B", ifnotfound = "B"), " vs ", get0("GROUP_A", ifnotfound = "A"),
           "** (positive fold change = higher in ", get0("GROUP_B", ifnotfound = "B"), ").  "),
    paste0("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M %Z"), " by ", get0("PIPELINE_VERSION", ifnotfound = "PROMISE-miR"), "."),
    "",
    "Open `1_key_results/` first. Every other folder supports it, in pipeline order:",
    "",
    "| Folder | What is in it |",
    "|---|---|",
    "| `1_key_results/` | The ranked miRNA candidates and a one-page run summary (also bundled in one Excel workbook) |",
    "| `2_expression_signature/` | Differential expression of genes and matched miRNAs; `qc/` holds sample and design checks |",
    "| `3_pathway_programs/` | Which programs are enriched in each group: GSEA, redundancy collapse, leading edges, TF activity, sample-level activity |",
    "| `4_mirna_scoring/` | How each miRNA was scored: the scoring inputs, tables for all miRNAs, and detail for the top candidates |",
    "| `5_robustness_validation/` | Stability of the signature (leave-one-out, bootstrap, classifier) and of the ranking (null model, weight and database sensitivity, baselines, benchmark) |",
    "| `6_figures/` | All figures by stage; ranking figures also have vector PDF copies in `pdf/` |",
    "| `7_run_record/` | Log, every parameter, package versions, input checksums and saved R objects |",
    "",
    "Importance: **START HERE** = read first; **supporting** = main tables behind the result; **detail** = audit, diagnostic or intermediate."
  )
  for (fd in unique(tbl$folder)) {
    sub <- tbl[tbl$folder == fd, ]
    out <- c(out, "", paste0("## ", fd), "", "| File | Importance | What it is |", "|---|---|---|",
             paste0("| `", basename(sub$file), "` | ", stars[as.character(sub$importance)], " | ", sub$what, " |"))
  }
  if (length(stale) > 0) {
    out <- c(out, "", "## Not written by this run", "",
             paste0("These ", length(stale), " file(s) were already in the folder (an earlier run or a ",
                    "different configuration). They are not part of these results; delete them or ",
                    "use a fresh --results-dir."), "",
             paste0("- `", sort(stale), "`"))
  }
  writeLines(out, file.path(root, "README_results_guide.md"))
  invisible(file.path(root, "README_results_guide.md"))
}

# Bundles the key CSVs into one workbook. The sheets are read back from the
# CSV files just written, so the workbook holds exactly the same values.
write_key_workbook <- function() {
  if (!requireNamespace("openxlsx", quietly = TRUE)) {
    message("openxlsx is not installed, so the key-results workbook was not written. ",
            "install.packages('openxlsx') to get it; every table is still in the CSV files.")
    return(invisible(NULL))
  }
  sheets <- c(
    "Top candidates"        = "quick_review",
    "Primary ranking"       = "ranked_mirnas",
    "Top by null"           = "null_top",
    "Seed-family collapsed" = "ranked_families",
    "Evidence tiers"        = "evidence_tiers",
    "Exploratory ranking"   = "ranking_unfiltered",
    "Null model resolution" = "null_resolution",
    "Pathways scored"       = "pathways_used_for_scoring",
    "Pathway signature"     = "pathway_signature_summary",
    "Benchmark"             = "benchmark",
    "Benchmark vs baseline" = "benchmark_paired",
    "Database sensitivity"  = "resource_sens_summary",
    "Run summary"           = "run_summary"
  )
  paths <- vapply(sheets, output_path, character(1))
  keep <- file.exists(paths) & written_this_run(paths)
  sheets <- sheets[keep]
  paths <- paths[keep]
  wb <- openxlsx::createWorkbook()
  header <- openxlsx::createStyle(textDecoration = "bold", fgFill = "#DCE6F1", border = "bottom")
  readme <- data.frame(
    sheet = c("", names(sheets)),
    contents = c(paste0("PROMISE-miR key results: ", GROUP_B, " vs ", GROUP_A, " (", DATASET_ID, "), ",
                        format(Sys.time(), "%Y-%m-%d"), ". Each sheet is a copy of the CSV file named below."),
                 vapply(sheets, function(k) gsub("{A}", GROUP_A, gsub("{B}", GROUP_B, output_spec(k)$description, fixed = TRUE), fixed = TRUE), character(1))),
    source_file = c("", file.path(OUTPUT_REGISTRY$folder[match(sheets, OUTPUT_REGISTRY$key)], basename(paths))),
    stringsAsFactors = FALSE
  )
  openxlsx::addWorksheet(wb, "Read me")
  openxlsx::writeData(wb, "Read me", readme, headerStyle = header)
  openxlsx::setColWidths(wb, "Read me", cols = 1:3, widths = c(24, 110, 70))
  for (i in seq_along(sheets)) {
    tbl <- data.table::fread(paths[[i]], data.table = FALSE, showProgress = FALSE)
    openxlsx::addWorksheet(wb, names(sheets)[i])
    openxlsx::writeData(wb, names(sheets)[i], tbl, headerStyle = header)
    openxlsx::freezePane(wb, names(sheets)[i], firstRow = TRUE)
    openxlsx::setColWidths(wb, names(sheets)[i], cols = seq_len(ncol(tbl)), widths = "auto")
  }
  path <- output_path("key_workbook")
  openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
  record_output(path)
}
