# =============================================================================
# Part 2 | Cancer-relevance labels for gene sets.
#
# Every gene set is tested; these labels are applied afterwards and only decide
# which significant sets are displayed and carried into miRNA scoring.
# Hallmark: the curated subset in CANCER_HALLMARK_KEEP. KEGG_LEGACY/Reactome:
# keyword match. C6: always flagged.
#
# C6 is reported in figures and tables as "concordant oncogenic annotation"
# rather than as an independently curated pathway, but note that every C6
# signature DOES enter the scored program universe when --include-c6 is TRUE
# (R/31_ranking_inputs.R, keep_c6_oncogenic), so C6 membership contributes to
# the program-opposition and coherence axes and to n_activated_programs in the
# matched null. Use --include-c6 FALSE to score curated pathways only.
#
# The keyword lists, the cancer name prefixes and the stemness pattern are all
# settings, not constants. Their defaults are the drug-resistance configuration
# used in the paper; see --cancer-pathway-keywords, --exclude-pathway-keywords,
# --cancer-pathway-prefixes and --stemness-pathway-pattern.
#
# --cancer-pathway-keywords only ADDS to the prefix list: narrowing it does not
# narrow the result, because a name matching any prefix is kept regardless, and
# the default prefixes include "HALLMARK_" (every Hallmark set). For a
# non-cancer two-state comparison use --program-relevance-filter=off to score
# every significant pathway, or pass an empty --cancer-pathway-prefixes to
# score on your own keywords alone.
# =============================================================================

# An empty or blank list must disable the rule, never collapse to "" - an empty
# regex matches every name, which would keep or veto everything silently.
.relevance_terms <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x)]
  x[nzchar(trimws(x))]
}
.cancer_terms  <- .relevance_terms(CANCER_PATHWAY_KEYWORD_LIST)
.exclude_terms <- .relevance_terms(EXCLUDE_PATHWAY_KEYWORD_LIST)
.prefix_terms  <- .relevance_terms(get0("CANCER_PATHWAY_PREFIX_LIST", ifnotfound = character(0)))
if (!length(.cancer_terms))
  stop("CANCER_PATHWAY_KEYWORD_LIST is empty. Use --program-relevance-filter=off to score every significant pathway.",
       call. = FALSE)
CANCER_PATHWAY_KEYWORDS  <- paste(.cancer_terms, collapse = "|")
NON_CANCER_EXCLUDE_REGEX <- if (length(.exclude_terms))
  paste(.exclude_terms, collapse = "|") else NA_character_
# Anchored at the start of the name, so "RB" matches RB_P107_DN but not ERBB2.
CANCER_PATHWAY_PREFIX_REGEX <- if (length(.prefix_terms))
  paste0("^", paste(.prefix_terms, collapse = "|^")) else NA_character_
.stem_pattern <- get0("STEMNESS_PATHWAY_PATTERN", ifnotfound = "(^|_)STEM(NESS)?(_|$)")
STEMNESS_PATHWAY_REGEX <- if (length(.stem_pattern) == 1L && !is.na(.stem_pattern) &&
                              nzchar(.stem_pattern)) .stem_pattern else NA_character_

# Returns TRUE for pathway names matching cancer/resistance biology.
# Used only as a POST-TEST display and scoring filter.
is_manuscript_cancer_pathway_name <- function(x) {
  x_upper <- toupper(as.character(x))
  # Classify each distinct name once: callers pass gene-level membership tables
  # (millions of rows, ~35,000 distinct names), and the keyword regex is slow.
  names_upper <- unique(x_upper)
  # Stemness only on token boundaries ("STEM" alone would match "SYSTEM").
  stemness_match <- if (is.na(STEMNESS_PATHWAY_REGEX)) rep(FALSE, length(names_upper)) else
    stringr::str_detect(names_upper, STEMNESS_PATHWAY_REGEX)
  prefix_match <- if (is.na(CANCER_PATHWAY_PREFIX_REGEX)) rep(FALSE, length(names_upper)) else
    stringr::str_detect(names_upper, CANCER_PATHWAY_PREFIX_REGEX)
  keep <- stemness_match |
    stringr::str_detect(names_upper, CANCER_PATHWAY_KEYWORDS) |
    prefix_match
  exclude <- if (is.na(NON_CANCER_EXCLUDE_REGEX)) rep(FALSE, length(names_upper))
             else stringr::str_detect(names_upper, NON_CANCER_EXCLUDE_REGEX)
  (keep & !exclude)[match(x_upper, names_upper)]
}

# ---- regression tests: "STEM" must not match "SYSTEM" ------------------------
# A bare "STEM" keyword once pulled every Reactome *_SYSTEM_* set (very large
# sets) into the activated list and inflated every miRNA's pathway coverage.
# 1. Bare "STEM" must not be a keyword.
stopifnot(!"STEM" %in% strsplit(CANCER_PATHWAY_KEYWORDS, "\\|", fixed = FALSE)[[1]])

# 2. The stemness pattern must be token-bounded: it must NOT fire on
#    "...SYSTEM", but MUST still fire on genuine stemness names. Skipped when
#    --stemness-pathway-pattern is disabled, which is a valid configuration.
if (!is.na(STEMNESS_PATHWAY_REGEX)) {
  .stem_rx_test <- STEMNESS_PATHWAY_REGEX
  stopifnot(!stringr::str_detect("REACTOME_NERVOUS_SYSTEM_DEVELOPMENT", .stem_rx_test))
  stopifnot(!stringr::str_detect("REACTOME_IMMUNE_SYSTEM",              .stem_rx_test))
  stopifnot(!stringr::str_detect("REACTOME_ADAPTIVE_IMMUNE_SYSTEM",     .stem_rx_test))
  stopifnot( stringr::str_detect("HALLMARK_STEM_CELL_UP",               .stem_rx_test))
  stopifnot( stringr::str_detect("SOME_SIGNATURE_STEMNESS",             .stem_rx_test))
  rm(.stem_rx_test)
}

# 3. Classifier-level: the original false positive stays excluded, and an
#    obvious true positive stays included. The second check only holds while
#    the shipped prefix list is in force; a user who narrows
#    --cancer-pathway-prefixes is deliberately excluding those names, so the
#    assertion is reported as a configuration note instead of stopping the run.
stopifnot(!is_manuscript_cancer_pathway_name("REACTOME_NERVOUS_SYSTEM_DEVELOPMENT"))
if (any(grepl("^HALLMARK_?$", toupper(.prefix_terms)))) {
  stopifnot(is_manuscript_cancer_pathway_name("HALLMARK_G2M_CHECKPOINT"))
  cat("Cancer-pathway keyword regression tests passed.\n")
} else {
  cat("Cancer-pathway keyword regression tests passed (narrowed configuration: ",
      length(.prefix_terms), " name prefix(es), stemness pattern ",
      if (is.na(STEMNESS_PATHWAY_REGEX)) "off" else "on",
      "; Hallmark sets are no longer kept by prefix).\n", sep = "")
}

# REACTOME_IMMUNE_SYSTEM is still flagged, deliberately, via "IMMUNE";
# MAX_GS_SIZE drops the largest umbrella sets before scoring.

filter_for_manuscript_pathways <- function(df, pathway_col = "pathway_name") {
  if (!pathway_col %in% colnames(df)) {
    stop("Pathway column not found: ", pathway_col)
  }
  keep_by_name   <- is_manuscript_cancer_pathway_name(df[[pathway_col]])
  keep_by_source <- rep(FALSE, nrow(df))
  if ("collection" %in% colnames(df)) {
    keep_by_source <- keep_by_source |
      as.character(df$collection) == "C6" |
      (as.character(df$collection) == "H" &
         as.character(df[[pathway_col]]) %in% CANCER_HALLMARK_KEEP)
  }
  df %>% dplyr::filter(keep_by_name | keep_by_source)
}

# mode = "wrap" breaks a long name onto a second line, which suits an axis with
# few categories because ggplot grows the panel to fit. With many categories
# the per-category pitch is fixed and a two-line label collides with its
# neighbours, so those call sites pass mode = "truncate" for one line each.
# MSigDB set names are upper case, so str_to_title() lower-cased every gene
# symbol and acronym inside them ("DNA REPLICATION" -> "Dna Replication").
# Case is now resolved token by token against this map. A token that is not
# listed keeps the previous title-cased form, so unlisted names are unchanged.
PATHWAY_LABEL_ACRONYMS <- c(
  "ABC", "ADME", "ADORA2B", "AKT", "AKT1", "ALK", "ALS", "ALT", "AMP", "AMPA", "AMPK", "AP",
  "APC", "ATF2", "ATM", "ATP", "ATR", "B1", "B2", "BAF", "BCAT", "BMAL1", "BMI1", "BRAF",
  "BRCA1", "CA2", "CD28", "CDC20", "CDC25A", "CDC6", "CDH1", "CDK", "CDK1", "CDK2", "CDS1",
  "CHK1", "CHK2", "COPI", "CREB", "CREB1", "CRX", "CSR", "CTIP", "D1", "DAG1", "DDX58",
  "DNA", "E1", "E17K", "E2", "E2F", "E2F1", "E2F3", "E2F6", "E3", "ECD", "ECM", "EED",
  "EGFR", "EIF4E", "EIF4GI", "EMT", "ER", "ERBB", "ERBB2", "ERBB3", "ERBB4", "ERK", "ERKS",
  "ESC", "EZH2", "FADD", "FBXL7", "FOXO", "FZD", "FZD2", "FZD4", "FZD5", "G1", "G2", "GCNP",
  "GDS748", "GLI1", "GLUR2", "GRB2", "GTSE1", "HATS", "HDAC1", "HDMS", "HDR", "HLH", "HOXA9",
  "HRR", "IFIH1", "IGA", "II", "III", "IL", "IL15", "IL2", "IL21", "IL6", "IRF", "IRF7",
  "JAK", "JAK2", "JNK", "KB", "KRAS", "L1", "LEF1", "LKB1", "LTE2", "MAP2K", "MAP3K8",
  "MAPK", "MAPK1", "MAPK3", "MAPK4", "MAPK6", "MEK", "MEL18", "MET", "MITF", "MLL3", "MLL4",
  "MMEJ", "MTOR", "MTORC1", "MYC", "N4", "NADE", "NER", "NF", "NFE2L2", "NFKB", "NHEJ",
  "NLR", "NLRP3", "NMDA", "NOTCH1", "NOTCH2", "NOTCH3", "NOTCH4", "NPC", "NR1H2", "NR1H3",
  "NRIF", "NRL", "NUMA", "ORC1", "P38MAPK", "P450", "P75NTR", "PCNA", "PDGF", "PERK", "PGF",
  "PI3K", "PI3KGAMMA", "PINK1", "PKC", "PKCA", "PRC1", "PRC2", "PRKN", "PTEN", "PTK6", "PTM",
  "RAB", "RAF", "RAF1", "RAS", "RB", "RB1", "RBL1", "RBL2", "RELA", "RHO", "RIP", "RIPK1",
  "RMTS", "RNA", "RNS", "ROR2", "ROS", "RPS14", "RSV", "RUNX3", "SASP", "SEMA4D", "SHC1",
  "SHH", "SKM", "SLBP", "SNF5", "SRC", "STAT", "STAT3", "STAT5", "STK33", "SUZ12", "TAK1",
  "TAZ", "TBK1", "TCF", "TGF", "TGFB", "TGFBR3", "TICAM1", "TLR", "TLR4", "TLR7", "TNF",
  "TNFA", "TNFR2", "TNFSF", "TP53", "TPL2", "TRAF3", "TRAF6", "UPR", "UV", "V1", "V2", "V6",
  "VEGF", "VEGFR2", "WDR5", "WNT", "WNT5A", "WWTR1", "YAP", "YAP1", "ZBP1"
)
PATHWAY_LABEL_ACRONYMS <- stats::setNames(PATHWAY_LABEL_ACRONYMS,
                                          PATHWAY_LABEL_ACRONYMS)
PATHWAY_LABEL_ACRONYMS[c("CAMP", "G2M", "MRNA", "P107", "P130", "P38", "P53",
                         "RRNA")] <-
  c("cAMP", "G2/M", "mRNA", "p107", "p130", "p38", "p53", "rRNA")

# Title case should not capitalise these unless they open the label.
PATHWAY_LABEL_LOWERCASE <- c("a", "an", "and", "as", "at", "by", "for", "from",
                             "in", "of", "on", "onto", "or", "the", "to",
                             "upon", "via", "with")

# Shown only when two collections carry the same set name.
PATHWAY_LABEL_COLLECTIONS <- c(HALLMARK = "Hallmark", REACTOME = "Reactome",
                               KEGG = "KEGG", WP = "WikiPathways",
                               BIOCARTA = "BioCarta", PID = "PID")

.promise_case_pathway <- function(s) {
  vapply(s, function(one) {
    if (is.na(one) || !nzchar(one)) return(one)
    parts <- regmatches(one, gregexpr("[A-Za-z0-9]+|[^A-Za-z0-9]+", one))[[1]]
    word <- grepl("^[A-Za-z0-9]+$", parts)
    if (!any(word)) return(one)
    first <- which(word)[1]
    for (i in which(word)) {
      hit <- PATHWAY_LABEL_ACRONYMS[toupper(parts[i])]
      if (!is.na(hit)) {
        parts[i] <- unname(hit)
      } else if (i != first && tolower(parts[i]) %in% PATHWAY_LABEL_LOWERCASE) {
        parts[i] <- tolower(parts[i])
      } else {
        parts[i] <- paste0(toupper(substring(parts[i], 1, 1)),
                           tolower(substring(parts[i], 2)))
      }
    }
    paste(parts, collapse = "")
  }, character(1), USE.NAMES = FALSE)
}

# mode = "wrap" breaks a long name onto a second line, which suits an axis with
# few categories because ggplot grows the panel to fit. With many categories
# the per-category pitch is fixed and a two-line label collides with its
# neighbours, so those call sites pass mode = "truncate" for one line each.
clean_pathway_label <- function(x, width = 55, mode = c("wrap", "truncate")) {
  mode <- match.arg(mode)
  # Resolve distinct names only, so a long table that repeats a pathway on
  # every gene row still gets one label per pathway.
  u <- unique(x)
  collection <- stringr::str_match(
    u, "^(HALLMARK|REACTOME|KEGG|WP|BIOCARTA|PID)_")[, 2]
  base <- .promise_case_pathway(
    stringr::str_squish(
      stringr::str_replace_all(
        stringr::str_replace(
          u, "^(HALLMARK|REACTOME|KEGG|WP|BIOCARTA|PID)_", ""), "_", " ")))
  short <- if (mode == "wrap") stringr::str_wrap(base, width = width)
           else stringr::str_trunc(base, width = width, ellipsis = "\u2026")
  # Dropping the collection prefix makes KEGG_DNA_REPLICATION and
  # REACTOME_DNA_REPLICATION the same string, which put two pathways on one
  # axis row; truncation can do the same to two long names. Name the
  # collection when that happens, and keep the untruncated name when the
  # clash is inside a single collection.
  tag_clashes <- function(lbl) {
    clash <- lbl %in% lbl[duplicated(lbl)]
    tag <- unname(PATHWAY_LABEL_COLLECTIONS[collection])
    use <- clash & !is.na(tag)
    lbl[use] <- paste0(lbl[use], " (", tag[use], ")")
    lbl
  }
  out <- tag_clashes(short)
  still <- out %in% out[duplicated(out)]
  if (any(still)) out[still] <- tag_clashes(base)[still]
  out[match(x, u)]
}
# ------------------------------------------------------------------
# is_cancer_relevant flag (POST-TEST display + scoring filter).
# ------------------------------------------------------------------
# Hallmark: cancer/resistance-relevant subset (CANCER_HALLMARK_KEEP).
# KEGG_LEGACY: cancer/resistance keyword match.
# C6: all signatures are oncogenic by definition — all flagged TRUE.
#     In figures and tables C6 is shown as "concordant oncogenic annotation"
#     not as independent pathway evidence.

label_cancer_relevance <- function(df) {
  df %>%
    dplyr::mutate(
      .is_reactome = stringr::str_detect(toupper(pathway_name), "^REACTOME_"),
      is_cancer_relevant = dplyr::case_when(
        collection == "H" & pathway_name %in% CANCER_HALLMARK_KEEP ~ TRUE,
        collection == "C6"                                          ~ TRUE,
        # When REACTOME_IS_CANCER_KEYWORD_MATCHED is FALSE, Reactome sets are
        # NOT keyword-filtered - they are all kept. Previously FALSE here
        # dropped every Reactome pathway, the opposite of what the flag says.
        collection == "C2" & .is_reactome &
          !isTRUE(REACTOME_IS_CANCER_KEYWORD_MATCHED)               ~ TRUE,
        collection == "C2" & .is_reactome &
          isTRUE(REACTOME_IS_CANCER_KEYWORD_MATCHED) &
          is_manuscript_cancer_pathway_name(pathway_name)           ~ TRUE,
        collection == "C2" & !.is_reactome &
          is_manuscript_cancer_pathway_name(pathway_name)           ~ TRUE,
        # Part 3 reads a CSV where collection may be absent/NA.
        is.na(collection) &
          is_manuscript_cancer_pathway_name(pathway_name)           ~ TRUE,
        TRUE ~ FALSE
      ),
      cancer_relevance_reason = dplyr::case_when(
        collection == "H"  & pathway_name %in% CANCER_HALLMARK_KEEP ~ "curated_cancer_hallmark",
        collection == "C6"                                          ~ "C6_oncogenic_signature_annotation_track",
        collection == "C2" & .is_reactome & is_cancer_relevant      ~ "REACTOME_cancer_keyword_match",
        collection == "C2" & !.is_reactome & is_cancer_relevant     ~ "KEGG_LEGACY_cancer_keyword_match",
        collection == "H"                                           ~ "hallmark_not_cancer_flagged",
        collection == "C2" & .is_reactome                           ~ "REACTOME_not_cancer_flagged",
        collection == "C2"                                          ~ "KEGG_LEGACY_not_cancer_flagged",
        is.na(collection) & is_cancer_relevant                      ~ "name_heuristic_no_collection_info",
        TRUE ~ "other"
      )
    ) %>%
    dplyr::select(-.is_reactome)
}
