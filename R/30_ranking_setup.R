# =============================================================================
# Part 3 | miRNA program-opposition ranking: setup.
#
# Ranks miRNAs whose targets drive the programs activated in group B, adding
# credit for miRNAs lost in group B when matched miRNA data exist. Part 3 reads
# Part 2's tables from disk but also needs functions and objects that exist
# only in the same R session (relevance classifier, expressed-gene universe,
# TF activity), so it cannot be run on its own.
# =============================================================================
log_event("Part 3 miRNA candidate prioritization started.")

if (!exists("label_cancer_relevance") || !exists("expressed_gene_universe")) {
  stop(
    "Part 3 cannot run on its own: it needs objects created by Part 2 in the\n",
    "same R session. Run this script from the top (it executes Sections 0-3 in\n",
    "order) rather than starting from the Part 3 section.",
    call. = FALSE
  )
}

# Fall back to miRTarBase alone if the merged target table was not built.
if (!file.exists(MIRNA_TARGET_FILE)) {
  .mtb_only <- MIRTARBASE_FILE
  if (file.exists(.mtb_only)) {
    message("Multi-source target table not found; falling back to miRTarBase-only:\n  ",
            .mtb_only, "\n(Section 0 may have been skipped — check S0_FORCE_REBUILD.)")
    MIRNA_TARGET_FILE <- .mtb_only
  }
}

# TRUE = only programs passing the relevance classifier are scored (default).
SCORING_RELEVANCE_GATE <- identical(CLI$PROGRAM_RELEVANCE_FILTER, "cancer")
if (!SCORING_RELEVANCE_GATE) {
  log_event("Program-relevance filter is OFF: every pathway passing the GSEA threshold is eligible for miRNA scoring.", level = "WARNING")
}

if (PRIMARY_NULL_FDR <= 0 || PRIMARY_NULL_FDR > 1) {
  stop("PRIMARY_NULL_FDR must be in (0, 1].", call. = FALSE)
}

# Gene tiers (defaults): inferred active TF 1.25 (whether or not the TF is a
# program gene or up-regulated), leading-edge driver 1.00, program member 0.50,
# up-DEG outside every activated program 0.15. Pathway strength modulates a
# tier but must not invert this order.
if (isTRUE(PROMOTE_ACTIVE_TF_TIER) &&
    GENE_TIER_ACTIVE_TF_DRIVER < GENE_TIER_LEADING_EDGE) {
  log_event(paste0("GENE_TIER_ACTIVE_TF_DRIVER (", GENE_TIER_ACTIVE_TF_DRIVER,
                   ") is below GENE_TIER_LEADING_EDGE (", GENE_TIER_LEADING_EDGE,
                   "); inferred active TF regulators will score BELOW ordinary leading-edge genes."),
            level = "WARNING")
}

if (!(GENE_TIER_LEADING_EDGE >= GENE_TIER_PATHWAY_MEMBER &&
      GENE_TIER_PATHWAY_MEMBER * 0.5 > GENE_TIER_DEG_ONLY)) {
  log_event(paste0("Gene tiers do not preserve driver > member > DEG-only ordering ",
                   "after pathway-strength modulation (LE=", GENE_TIER_LEADING_EDGE,
                   ", member=", GENE_TIER_PATHWAY_MEMBER,
                   ", deg_only=", GENE_TIER_DEG_ONLY, ")."), level = "WARNING")
}

# ---- run identity and input manifest ----------------------------------------------

RUN_ID <- paste0(
  format(Sys.time(), "%Y%m%d_%H%M%S"),
  "_seed",
  MIRNA_STAT_SEED
)

.manifest_paths <- unique(stats::na.omit(c(
  COUNT_FILE, METADATA_FILE, MIRNA_COUNT_FILE, MIRNA_METADATA_FILE,
  DEG_FILE, GSEA_FILE, LEADING_EDGE_FILE,
  MIRNA_TARGET_FILE, MULTISOURCE_TARGET_FILE, MULTISOURCE_AUDIT_FILE, MULTISOURCE_VERSION_FILE,
  MIRTARBASE_FILE, MIRDB_FILE, REFSEQ_MAP_FILE, MIRBASE_MATURE_FA,
  if (isTRUE(RUN_GOLD_STANDARD_BENCHMARK)) GOLD_STANDARD_FILE,
  DEPMAP_GENE_EFFECT_FILE, DEPMAP_MODEL_FILE,
  DEPMAP_COMMON_ESSENTIAL_FILE
)))

run_manifest <- tibble::tibble(
  run_id = RUN_ID,
  pipeline_version = PIPELINE_VERSION,
  target_db_schema = TARGET_DB_SCHEMA_VERSION,
  path = .manifest_paths,
  exists = file.exists(.manifest_paths),
  bytes = file.info(.manifest_paths)$size,
  modified = as.character(file.info(.manifest_paths)$mtime),
  sha256 = vapply(
    .manifest_paths,
    function(f) {
      if (!file.exists(f)) return(NA_character_)
      con <- file(f, "rb")
      on.exit(close(con))
      as.character(openssl::sha256(con))
    },
    character(1)
  )
)

set.seed(MIRNA_STAT_SEED)
options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 900)

# ---- packages -----------------------------------------------------------------------

cran_pkgs <- c(
  "tidyverse", "data.table", "janitor", "ggplot2", "ggrepel",
  "forcats", "scales", "stringr", "pheatmap", "ggalluvial", "digest"
)
bioc_pkgs <- c("DESeq2", "msigdbr")

install_if_missing(cran_pkgs, bioc = FALSE)
install_if_missing(bioc_pkgs, bioc = TRUE)

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(janitor)
  library(ggplot2)
  library(ggrepel)
  library(forcats)
  library(scales)
  library(stringr)
  library(DESeq2)
  library(msigdbr)
})

cat("Packages loaded.\n\n")
cat("Output directory:", RESULTS_DIR, "\n\n")
