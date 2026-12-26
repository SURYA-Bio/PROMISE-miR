# =============================================================================
# Part 2 | Final pathway signature table.
#
# Representative programs with their biology module, driver genes, ssGSEA
# concordance and leave-one-out stability, combined into a confidence class.
# =============================================================================

# Exact-name lookup for broad biology modules.
# This is intentionally NOT a regex — module assignment is by exact pathway
# name so it is transparent and hand-correctable.
#
# The CSV at databases/pathways/pathway_biology_module_lookup_manual.csv is
# written on first run. Edit it to add or correct assignments.
# Any pathway showing "unassigned_review_needed" needs a row added there.
#
# biology_module_primary  = the canonical biological axis for manuscript text
# biology_module_secondary = finer mechanistic sub-label

default_pathway_module_lookup <- tibble::tribble(
  ~pathway_name,                                         ~biology_module_primary,           ~biology_module_secondary,

  # ---- Hallmark: cell cycle / proliferation ----
  "HALLMARK_E2F_TARGETS",                                "cell_cycle_proliferation",         "replication_transcriptional_program",
  "HALLMARK_G2M_CHECKPOINT",                             "cell_cycle_proliferation",         "mitosis_checkpoint",
  "HALLMARK_MITOTIC_SPINDLE",                            "cell_cycle_proliferation",         "mitosis_spindle",
  "HALLMARK_MYC_TARGETS_V1",                             "cell_cycle_proliferation",         "MYC_transcriptional_program",
  "HALLMARK_MYC_TARGETS_V2",                             "cell_cycle_proliferation",         "MYC_transcriptional_program",

  # ---- Hallmark: DNA damage / repair ----
  "HALLMARK_DNA_REPAIR",                                 "DNA_damage_repair",                "genome_maintenance",

  # ---- Hallmark: apoptosis / p53 ----
  "HALLMARK_APOPTOSIS",                                  "apoptosis_cell_death",             "stress_response",
  "HALLMARK_P53_PATHWAY",                                "p53_stress_response",              "cell_cycle_apoptosis",

  # ---- Hallmark: EMT / invasion / angiogenesis ----
  "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",          "EMT_plasticity_invasion",          "ECM_adhesion",
  "HALLMARK_APICAL_JUNCTION",                            "EMT_plasticity_invasion",          "ECM_adhesion",
  "HALLMARK_ANGIOGENESIS",                               "EMT_plasticity_invasion",          "angiogenesis",

  # ---- Hallmark: oncogenic signalling ----
  "HALLMARK_KRAS_SIGNALING_UP",                          "MAPK_RAS_growth_signaling",        "oncogenic_signaling",
  "HALLMARK_KRAS_SIGNALING_DN",                          "MAPK_RAS_growth_signaling",        "oncogenic_signaling",
  "HALLMARK_PI3K_AKT_MTOR_SIGNALING",                    "PI3K_AKT_mTOR",                   "growth_survival_signaling",
  "HALLMARK_MTORC1_SIGNALING",                           "PI3K_AKT_mTOR",                   "metabolism_growth",
  "HALLMARK_WNT_BETA_CATENIN_SIGNALING",                 "WNT_stemness_plasticity",          "developmental_signaling",
  "HALLMARK_NOTCH_SIGNALING",                            "WNT_stemness_plasticity",          "developmental_signaling",
  "HALLMARK_HEDGEHOG_SIGNALING",                         "WNT_stemness_plasticity",          "developmental_signaling",
  "HALLMARK_TGF_BETA_SIGNALING",                         "TGF_beta_EMT",                    "plasticity_invasion",

  # ---- Hallmark: immune / inflammation ----
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",                   "immune_inflammation",              "NFkB_stress_survival",
  "HALLMARK_INFLAMMATORY_RESPONSE",                      "immune_inflammation",              "cytokine_response",
  "HALLMARK_INTERFERON_ALPHA_RESPONSE",                  "immune_inflammation",              "interferon_response",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",                  "immune_inflammation",              "interferon_response",
  "HALLMARK_IL6_JAK_STAT3_SIGNALING",                    "immune_inflammation",              "JAK_STAT_signaling",
  "HALLMARK_IL2_STAT5_SIGNALING",                        "immune_inflammation",              "JAK_STAT_signaling",
  "HALLMARK_COMPLEMENT",                                 "immune_inflammation",              "innate_immune_response",

  # ---- Hallmark: stress adaptation ----
  "HALLMARK_HYPOXIA",                                    "stress_adaptation",                "hypoxia_HIF",
  "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY",            "stress_adaptation",                "oxidative_stress",
  "HALLMARK_UNFOLDED_PROTEIN_RESPONSE",                  "stress_adaptation",                "ER_stress",

  # ---- Hallmark: drug resistance / detox ----
  "HALLMARK_XENOBIOTIC_METABOLISM",                      "drug_transport_detox",             "metabolism_detoxification",

  # ---- Hallmark: metabolism ----
  "HALLMARK_GLYCOLYSIS",                                 "metabolism",                       "glycolysis",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION",                  "metabolism",                       "mitochondrial_OXPHOS",
  "HALLMARK_FATTY_ACID_METABOLISM",                      "metabolism",                       "lipid_metabolism",
  "HALLMARK_CHOLESTEROL_HOMEOSTASIS",                    "metabolism",                       "lipid_metabolism",

  # ---- KEGG: cell cycle / proliferation ----
  "KEGG_CELL_CYCLE",                                     "cell_cycle_proliferation",         "canonical_KEGG",
  "KEGG_DNA_REPLICATION",                                "cell_cycle_proliferation",         "DNA_replication",
  "KEGG_OOCYTE_MEIOSIS",                                 "cell_cycle_proliferation",         "meiosis",

  # ---- KEGG: DNA damage / repair (expanded) ----
  "KEGG_MISMATCH_REPAIR",                                "DNA_damage_repair",                "MMR",
  "KEGG_BASE_EXCISION_REPAIR",                           "DNA_damage_repair",                "BER",
  "KEGG_NUCLEOTIDE_EXCISION_REPAIR",                     "DNA_damage_repair",                "NER",
  "KEGG_HOMOLOGOUS_RECOMBINATION",                       "DNA_damage_repair",                "HR",
  "KEGG_NON_HOMOLOGOUS_END_JOINING",                     "DNA_damage_repair",                "NHEJ",
  "KEGG_FANCONI_ANEMIA_PATHWAY",                         "DNA_damage_repair",                "Fanconi_ICL_repair",

  # ---- KEGG: apoptosis / p53 ----
  "KEGG_P53_SIGNALING_PATHWAY",                          "p53_stress_response",              "canonical_KEGG",
  "KEGG_APOPTOSIS",                                      "apoptosis_cell_death",             "canonical_KEGG",

  # ---- KEGG: chromatin / epigenetics ----
  "KEGG_CHROMATIN_ORGANIZATION",                         "chromatin_epigenetic_regulation",  "chromatin_remodeling",

  # ---- KEGG: protein homeostasis ----
  "KEGG_PROTEASOME",                                     "protein_homeostasis",              "proteasome_degradation",
  "KEGG_UBIQUITIN_MEDIATED_PROTEOLYSIS",                 "protein_homeostasis",              "ubiquitin_proteasome",
  "KEGG_AUTOPHAGY_ANIMAL",                               "protein_homeostasis",              "autophagy",
  "KEGG_RNA_DEGRADATION",                                "protein_homeostasis",              "mRNA_surveillance",

  # ---- KEGG: RNA processing ----
  "KEGG_SPLICEOSOME",                                    "RNA_processing",                   "alternative_splicing",
  "KEGG_RNA_POLYMERASE",                                 "RNA_processing",                   "transcription",

  # ---- KEGG: oncogenic signalling ----
  "KEGG_MAPK_SIGNALING_PATHWAY",                         "MAPK_RAS_growth_signaling",        "canonical_KEGG",
  "KEGG_ERBB_SIGNALING_PATHWAY",                         "RTK_growth_signaling",             "canonical_KEGG",
  "KEGG_VEGF_SIGNALING_PATHWAY",                         "RTK_growth_signaling",             "angiogenesis",
  "KEGG_WNT_SIGNALING_PATHWAY",                         "WNT_stemness_plasticity",           "canonical_KEGG",
  "KEGG_HEDGEHOG_SIGNALING_PATHWAY",                     "WNT_stemness_plasticity",          "canonical_KEGG",
  "KEGG_NOTCH_SIGNALING_PATHWAY",                        "WNT_stemness_plasticity",          "canonical_KEGG",
  "KEGG_TGF_BETA_SIGNALING_PATHWAY",                     "TGF_beta_EMT",                    "canonical_KEGG",
  "KEGG_JAK_STAT_SIGNALING_PATHWAY",                     "immune_inflammation",              "JAK_STAT_signaling",
  "KEGG_PI3K_AKT_SIGNALING_PATHWAY",                     "PI3K_AKT_mTOR",                   "canonical_KEGG",
  "KEGG_MTOR_SIGNALING_PATHWAY",                         "PI3K_AKT_mTOR",                   "canonical_KEGG",

  # ---- KEGG: EMT / ECM / invasion ----
  "KEGG_FOCAL_ADHESION",                                 "ECM_invasion_adhesion",            "canonical_KEGG",
  "KEGG_ECM_RECEPTOR_INTERACTION",                       "ECM_invasion_adhesion",            "canonical_KEGG",
  "KEGG_REGULATION_OF_ACTIN_CYTOSKELETON",               "migration_invasion",               "canonical_KEGG",
  "KEGG_CELL_ADHESION_MOLECULES",                        "ECM_invasion_adhesion",            "canonical_KEGG",

  # ---- KEGG: immune ----
  "KEGG_TOLL_LIKE_RECEPTOR_SIGNALING_PATHWAY",           "immune_inflammation",              "innate_TLR_signaling",
  "KEGG_NOD_LIKE_RECEPTOR_SIGNALING_PATHWAY",            "immune_inflammation",              "innate_NLR_signaling",
  "KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION",         "immune_inflammation",              "cytokine_network",
  "KEGG_CHEMOKINE_SIGNALING_PATHWAY",                    "immune_inflammation",              "cytokine_network",

  # ---- KEGG: drug resistance / transport ----
  "KEGG_ABC_TRANSPORTERS",                               "drug_transport_detox",             "efflux_pump",
  "KEGG_DRUG_METABOLISM_CYTOCHROME_P450",                "drug_transport_detox",             "CYP450_metabolism",
  "KEGG_METABOLISM_OF_XENOBIOTICS_BY_CYTOCHROME_P450",   "drug_transport_detox",             "CYP450_metabolism",
  "KEGG_GLUTATHIONE_METABOLISM",                         "drug_transport_detox",             "redox_detox",

  # ---- KEGG: metabolism ----
  "KEGG_GLYCOLYSIS_GLUCONEOGENESIS",                     "metabolism",                       "glycolysis",
  "KEGG_OXIDATIVE_PHOSPHORYLATION",                      "metabolism",                       "mitochondrial_OXPHOS",
  "KEGG_FATTY_ACID_METABOLISM",                          "metabolism",                       "lipid_metabolism",
  "KEGG_FATTY_ACID_DEGRADATION",                         "metabolism",                       "lipid_metabolism",
  "KEGG_SPHINGOLIPID_METABOLISM",                        "metabolism",                       "lipid_metabolism",
  "KEGG_ONE_CARBON_POOL_BY_FOLATE",                      "metabolism",                       "folate_nucleotide",
  "KEGG_PURINE_METABOLISM",                              "metabolism",                       "nucleotide_biosynthesis",
  "KEGG_PYRIMIDINE_METABOLISM",                          "metabolism",                       "nucleotide_biosynthesis",
  "KEGG_PENTOSE_PHOSPHATE_PATHWAY",                      "metabolism",                       "redox_biosynthesis",

  # ---- KEGG: cancer context (disease-named sets) ----
  "KEGG_PATHWAYS_IN_CANCER",                             "broad_cancer_signaling",           "canonical_KEGG",
  "KEGG_OVARIAN_CANCER",                                 "cancer_context_signature",         "canonical_KEGG",
  "KEGG_PANCREATIC_CANCER",                              "cancer_context_signature",         "canonical_KEGG",
  "KEGG_BLADDER_CANCER",                                 "cancer_context_signature",         "canonical_KEGG",
  "KEGG_BREAST_CANCER",                                  "cancer_context_signature",         "canonical_KEGG",
  "KEGG_COLORECTAL_CANCER",                              "cancer_context_signature",         "canonical_KEGG",
  "KEGG_ENDOMETRIAL_CANCER",                             "cancer_context_signature",         "canonical_KEGG",
  "KEGG_GASTRIC_CANCER",                                 "cancer_context_signature",         "canonical_KEGG",
  "KEGG_GLIOMA",                                         "cancer_context_signature",         "canonical_KEGG",
  "KEGG_HEPATOCELLULAR_CARCINOMA",                       "cancer_context_signature",         "canonical_KEGG",
  "KEGG_MELANOMA",                                       "cancer_context_signature",         "canonical_KEGG",
  "KEGG_PROSTATE_CANCER",                                "cancer_context_signature",         "canonical_KEGG",
  "KEGG_RENAL_CELL_CARCINOMA",                           "cancer_context_signature",         "canonical_KEGG",
  "KEGG_THYROID_CANCER",                                 "cancer_context_signature",         "canonical_KEGG",
  "KEGG_SMALL_CELL_LUNG_CANCER",                         "cancer_context_signature",         "canonical_KEGG",
  "KEGG_NON_SMALL_CELL_LUNG_CANCER",                     "cancer_context_signature",         "canonical_KEGG",
  "KEGG_CHRONIC_MYELOID_LEUKEMIA",                       "cancer_context_signature",         "canonical_KEGG",
  "KEGG_ACUTE_MYELOID_LEUKEMIA",                         "cancer_context_signature",         "canonical_KEGG"
)

manual_module_file <- file.path(PROJECT_DIR, "databases/pathways/pathway_biology_module_lookup_manual.csv")
if (!file.exists(manual_module_file)) {
  dir.create(dirname(manual_module_file), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(
    default_pathway_module_lookup,
    manual_module_file,
    row.names = FALSE
  )
  if (!file.exists(manual_module_file)) {
    stop("Failed to write manual pathway-module lookup: ", manual_module_file)
  }
  message(
    "Wrote default pathway module lookup to: ", manual_module_file, "\n",
    "Edit this file to add or correct module assignments for any pathway ",
    "showing 'unassigned_review_needed'."
  )
}

manual_module_lookup <- tryCatch({
  read.csv(manual_module_file, stringsAsFactors = FALSE) %>% janitor::clean_names()
}, error = function(e) {
  message("Could not read manual module file; using built-in defaults.")
  default_pathway_module_lookup
})

module_lookup <- manual_module_lookup %>%
  dplyr::transmute(
    pathway_name             = as.character(pathway_name),
    biology_module_primary   = as.character(biology_module_primary),
    biology_module_secondary = as.character(biology_module_secondary)
  ) %>%
  dplyr::distinct(pathway_name, .keep_all = TRUE)

# The fallback uses gsea_cancer_df (relevance-filtered) not gsea_df (full universe).
signature_base <- if (exists("representative_pathways") && nrow(representative_pathways) > 0) {
  representative_pathways %>%
    dplyr::mutate(is_representative_nonredundant_pathway = TRUE)
} else {
  message("representative_pathways not found; using all significant cancer-relevant pathways as signature base.")
  gsea_cancer_df %>%
    dplyr::filter(padj <= GSEA_FDR_CUTOFF) %>%
    dplyr::mutate(
      pathway_cluster_id                   = NA_character_,
      representative_pathway               = pathway_name,
      statistically_strongest_pathway      = pathway_name,
      n_cluster_members                    = 1L,
      cluster_best_FDR                     = padj,
      cluster_best_abs_NES                 = abs(NES),
      member_pathways                      = pathway_name,
      is_representative_nonredundant_pathway = FALSE
    )
}

pathway_driver_summary <- representative_leading_edge_long %>%
  dplyr::group_by(pathway_name) %>%
  dplyr::summarise(
    leading_edge_drivers                 = collapse_unique(gene_key[order(padj_gene)], n = 40),
    leading_edge_drivers_sign_concordant = collapse_unique(
      gene_key[gene_pathway_sign_concordant %in% TRUE], n = 40),
    tf_or_regulator_drivers              = collapse_unique(
      gene_key[is_tf_or_regulator %in% TRUE], n = 30),
    n_leading_edge_drivers               = dplyr::n_distinct(gene_key),
    n_sign_concordant_drivers            = dplyr::n_distinct(
      gene_key[gene_pathway_sign_concordant %in% TRUE]),
    n_tf_or_regulator_drivers            = dplyr::n_distinct(
      gene_key[is_tf_or_regulator %in% TRUE]),
    .groups = "drop"
  )

pathway_signature_summary <- signature_base %>%
  dplyr::select(
    dplyr::any_of(c(
      "pathway_cluster_id", "pathway_name", "representative_pathway",
      "statistically_strongest_pathway", "collection", "subcollection",
      "is_cancer_relevant", "cancer_relevance_reason",
      "direction", "NES", "pval", "padj", "strict_significant",
      "exploratory_significant", "n_leading_edge_genes", "leading_edge_genes",
      "n_cluster_members", "cluster_best_FDR", "cluster_best_abs_NES",
      "strongest_NES", "strongest_FDR", "strongest_collection",
      "member_pathways", "is_representative_nonredundant_pathway",
      "proxy_selection_rule"
    ))
  ) %>%
  dplyr::left_join(module_lookup, by = "pathway_name") %>%
  dplyr::mutate(
    biology_module_primary = dplyr::coalesce(
      biology_module_primary,
      dplyr::if_else(
        collection == "C6",
        "C6_oncogenic_annotation_track",
        "unassigned_review_needed"
      )
    ),
    biology_module_secondary = dplyr::coalesce(
      biology_module_secondary,
      dplyr::if_else(
        collection == "C6",
        "concordant_oncogenic_signature_not_validation",
        NA_character_
      )
    )
  ) %>%
  dplyr::left_join(pathway_driver_summary, by = "pathway_name") %>%
  dplyr::left_join(
    pathway_activity_concordance %>%
      dplyr::select(
        pathway_name,
        ssgsea_mean_group_A,
        ssgsea_mean_group_B,
        ssgsea_delta_group_B_minus_A,
        ssgsea_effect_size_cohen_d,
        ssgsea_direction,
        pathway_logFC,
        pathway_padj,
        fgsea_ssgsea_direction_concordant
      ),
    by = "pathway_name"
  ) %>%
  dplyr::left_join(
    if (exists("loo_pathway_stability_summary") &&
        !is.null(loo_pathway_stability_summary) &&
        nrow(loo_pathway_stability_summary) > 0) {
      loo_pathway_stability_summary %>%
        dplyr::select(
          pathway_name,
          n_loo_successful,
          loo_same_direction_frequency,
          loo_significant_frequency,
          loo_significant_same_direction_frequency,
          stable_pathway_signature,
          destabilizing_removed_samples
        )
    } else {
      tibble::tibble(
        pathway_name                         = character(),
        n_loo_successful                     = numeric(),
        loo_same_direction_frequency         = numeric(),
        loo_significant_frequency            = numeric(),
        loo_significant_same_direction_frequency = numeric(),
        stable_pathway_signature             = logical(),
        destabilizing_removed_samples        = character()
      )
    },
    by = "pathway_name"
  ) %>%
  dplyr::mutate(
    loo_available = !is.na(loo_same_direction_frequency),

    # confidence_class draws on three independent axes:
    #   1. fgsea FDR (strict = padj <= GSEA_STRICT_FDR; exploratory = padj <= GSEA_FDR_CUTOFF)
    #   2. ssGSEA direction concordance (genuinely independent axis at n=3)
    #   3. LOO direction and significance stability (robust to single-sample removal)
    #
    # When LOO is unavailable (RUN_PATHWAY_LEVEL_LOO = FALSE or all folds failed),
    # the tier falls back to fgsea + ssGSEA only, clearly labelled.
    confidence_class = dplyr::case_when(

      # Tier 1 — highest: strict FDR + ssGSEA concordant + LOO direction stable + LOO significant stable
      strict_significant %in% TRUE &
        fgsea_ssgsea_direction_concordant %in% TRUE &
        loo_available &
        loo_same_direction_frequency         >= LOO_DIRECTION_STABLE_CUTOFF &
        loo_significant_same_direction_frequency >= LOO_SIGNIFICANT_STABLE_CUTOFF
        ~ "high_confidence_core",

      # Tier 1 (no LOO) — strict FDR + ssGSEA concordant, LOO not run
      strict_significant %in% TRUE &
        fgsea_ssgsea_direction_concordant %in% TRUE &
        !loo_available
        ~ "high_confidence_core_no_LOO",

      # Tier 2 — exploratory FDR + ssGSEA concordant + LOO direction stable
      exploratory_significant %in% TRUE &
        fgsea_ssgsea_direction_concordant %in% TRUE &
        loo_available &
        loo_same_direction_frequency >= CLI$MODERATE_PATHWAY_LOO_DIRECTION_CUTOFF
        ~ "moderate_confidence_supported",

      # Tier 2 (no LOO) — exploratory FDR + ssGSEA concordant
      exploratory_significant %in% TRUE &
        fgsea_ssgsea_direction_concordant %in% TRUE &
        !loo_available
        ~ "moderate_confidence_supported_no_LOO",

      # Tier 3 — exploratory FDR + ssGSEA concordant, LOO not stable
      exploratory_significant %in% TRUE &
        fgsea_ssgsea_direction_concordant %in% TRUE
        ~ "ssGSEA_supported_exploratory",

      # Tier 4 — exploratory FDR only
      exploratory_significant %in% TRUE
        ~ "fgsea_only_exploratory",

      # Tier 5 — did not reach exploratory FDR
      TRUE ~ "low_confidence"
    ),

    direction_plain = nes_direction(NES, none = "neutral")
  ) %>%
  dplyr::group_by(biology_module_primary) %>%
  dplyr::mutate(n_representative_pathways_in_module = dplyr::n()) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(
    factor(confidence_class, levels = c(
      "high_confidence_core",
      "high_confidence_core_no_LOO",
      "moderate_confidence_supported",
      "moderate_confidence_supported_no_LOO",
      "ssGSEA_supported_exploratory",
      "fgsea_only_exploratory",
      "low_confidence"
    )),
    padj,
    dplyr::desc(abs(NES))
  )

# Report how many pathways still need module assignment.
n_unassigned <- sum(
  pathway_signature_summary$biology_module_primary == "unassigned_review_needed",
  na.rm = TRUE
)
if (n_unassigned > 0) {
  message(
    n_unassigned, " pathway(s) have biology_module_primary = 'unassigned_review_needed'.\n",
    "Add them to: ", manual_module_file
  )
  cat("Unassigned pathways (add to manual lookup CSV):\n")
  print(
    pathway_signature_summary %>%
      dplyr::filter(biology_module_primary == "unassigned_review_needed") %>%
      dplyr::select(pathway_name, collection, NES, padj, confidence_class)
  )
}

save_table(pathway_signature_summary, "pathway_signature_summary")

cat("Final pathway signature table written.\n")
cat("Pathways in final signature table:", nrow(pathway_signature_summary), "\n")
cat("confidence_class breakdown:\n")
print(table(pathway_signature_summary$confidence_class))
cat("biology_module_primary breakdown:\n")
print(table(pathway_signature_summary$biology_module_primary))
cat("\n")


