# Read-only adapter for completed PROMISE-miR runs. No dependency on a live
# analysis session, MSigDB downloads or an R workspace image.
rb_csv <- function(path, ...) {
  if (!file.exists(path)) stop("Missing input: ", path, call. = FALSE)
  data.table::fread(path, data.table = FALSE, na.strings = c("", "NA"),
                    showProgress = FALSE, ...)
}
rb_sha <- function(path) {
  con <- file(path, "rb")
  on.exit(close(con))
  paste0(openssl::sha256(con))
}
rb_one <- function(dir, pattern) {
  candidates <- list.files(dir, pattern, full.names = TRUE)
  if (length(candidates) != 1L) stop("Expected one file matching ", pattern, " in ", dir)
  candidates
}
rb_require <- function(tbl, columns, label) {
  missing <- setdiff(columns, names(tbl))
  if (length(missing)) stop(label, " is missing: ", paste(missing, collapse = ", "))
}
rb_targets <- function(cache, expected) {
  hash <- rb_sha(cache)
  if (length(expected) != 1L || !identical(tolower(expected), hash))
    stop("Target cache does not match the archived run manifest. Restore the matching cache.")
  t <- rb_csv(cache, select = c("mirna", "mirna_key", "gene_key", "target_weight",
                                "is_functionally_supported", "is_unclassified"))
  if (anyNA(t) || any(!is.finite(t$target_weight)) || !is.logical(t$is_unclassified) ||
      !is.logical(t$is_functionally_supported))
    stop("Incomplete or incompatible tiered target cache.")
  t <- t %>% dplyr::filter(target_weight > 0) %>%
    dplyr::transmute(mirna, mirna_key, target = gene_key,
                     conf_weight = pmin(target_weight, 2),
                     is_validated = is_functionally_supported, is_unclassified) %>%
    dplyr::arrange(mirna_key, target)
  if (anyDuplicated(t[c("mirna_key","target")])) stop("Duplicate target pairs in tiered cache.")
  t
}

rb_replay <- function(project, root, result = file.path(project,"results")) {
  project <- normalizePath(project, winslash = "/", mustWork = TRUE)
  result <- normalizePath(result, winslash="/", mustWork=TRUE)
  record <- file.path(result, "7_run_record")
  settings <- file.path(record, "PROMISE_miR_run_parameters.tsv")
  mpath <- file.path(record, "run_manifest.csv")
  p <- rb_csv(settings, colClasses = "character")
  if (anyDuplicated(p$parameter)) stop("Ambiguous run settings.")
  params <- setNames(p$value, p$parameter)
  manifest <- rb_csv(mpath)
  obj <- file.path(record, "objects", "miRNA_reversal_final_manuscript_object.rds")
  d <- readRDS(obj)
  degfile <- rb_one(file.path(result, "2_expression_signature"), "^DEG_.+_with_rank[.]csv$")
  de <- rb_csv(degfile)
  rb_require(de, c("gene_key","shrunk_log2FC","padj","rank_score"), "DEG results")
  csv <- file.path(result, "1_key_results", "ranked_miRNA_program_opposition.csv")
  saved <- rb_csv(csv)
  ref <- as.data.frame(d$ranked_miRNAs)
  rb_require(ref, c("mirna_key","rank","top_targeted_pathway","n_targets_universe",
                    "specificity_q","integrated_priority_score"), "Ranking")
  if (!nrow(ref) || !identical(saved$mirna_key, ref$mirna_key) ||
      !identical(as.integer(ref$rank), seq_len(nrow(ref))) ||
      any(saved$rank != ref$rank) ||
      !isTRUE(all.equal(saved$integrated_priority_score, ref$integrated_priority_score, tolerance = 1e-12)))
    stop("Archived RDS and published priority table disagree.")
  orig <- gsub("\\\\", "/", params[["MIRNA_TARGET_FILE"]])
  base <- paste0(sub("/$", "", gsub("\\\\", "/", params[["PROJECT_DIR"]])), "/")
  cache <- if (startsWith(orig, base)) file.path(project, substring(orig, nchar(base)+1L)) else orig
  message("Checking input cache and preparing scoring inputs ...")
  mt <- rb_targets(cache, manifest$sha256[gsub("\\\\", "/",manifest$path) == orig])
  paths <- c(manifest = mpath, settings = settings, saved_object = obj, primary = csv,
             expression = degfile, target_cache = cache)

  # Keep all project-specific constants, lookup tables and functions local.
  e <- new.env(parent = environment(rb_replay))
  sys.source(file.path(root, "R", "06_scoring_core.R"), envir = e)
  for (nm in names(d$score_weights)) e[[nm]] <- d$score_weights[[nm]]
  for (nm in c("MIN_TARGETS_PER_PROGRAM_HIT","MIN_TARGETS_IN_GENE_UNIVERSE",
               "MIN_TARGET_HITS_TO_SCORE")) {
    e[[nm]] <- as.integer(params[[nm]])
    if (!is.finite(e[[nm]])) stop("Missing threshold ",nm)
  }
  e$mirna_de <- d$mirna_de
  e$W_EXPRESSION_LOSS_EFFECTIVE <- if (NROW(d$mirna_de)) e$W_EXPRESSION_LOSS else 0
  e$active_targetable_long <- d$active_targetable_long
  e$suppressed_targetable_long <- d$suppressed_targetable_long
  e$active_tf_tbl <- NULL
  if (NROW(d$tf_influence)) {
    e$active_tf_tbl <- d$tf_influence %>% dplyr::filter(is_active_driver %in% TRUE) %>%
      dplyr::transmute(target = p3_clean_gene_symbol(tf), tf_influence_raw) %>%
      dplyr::filter(!is.na(target), target != "")
  }
  e$deg <- de %>% dplyr::transmute(gene_key = p3_clean_gene_symbol(gene_key),
      lfc = shrunk_log2FC, p = pmax(dplyr::coalesce(padj, 1), 1e-300),
      expressed = !is.na(rank_score),
      gene_weight_0_1 = scale01(abs(lfc) * p3_safe_neglog10(p, as.numeric(params[["TARGET_GENE_NEGLOG10_CAP"]])))) %>%
    dplyr::filter(!is.na(gene_key), gene_key != "", !is.na(lfc)) %>%
    dplyr::arrange(gene_key, p, dplyr::desc(abs(lfc))) %>% dplyr::distinct(gene_key, .keep_all = TRUE)
  gate <- e$deg$gene_key
  if (isTRUE(as.logical(params[["RESTRICT_TARGETS_TO_EXPRESSED"]]))) gate <- gate[e$deg$expressed]
  keep <- mt$target %in% gate
  if (isTRUE(as.logical(params[["REQUIRE_MIRNA_MEASURED_FOR_RANKING"]])))
    keep <- keep & mt$mirna_key %in% d$mirna_de$mirna_key
  sig <- e$deg[e$deg$p <= as.numeric(params[["DEG_FDR_FOR_TARGETS"]]), ]
  e$gene_weight_up <- sig[sig$lfc > 0,c("gene_key","gene_weight_0_1")]
  down <- if (isTRUE(e$PENALISE_DOWN_DEGS_OUTSIDE_PROGRAMS))
    sig[sig$lfc < 0, c("gene_key","gene_weight_0_1")] else NULL
  e$protective_tier_tbl <- e$build_gene_tier_table(e$suppressed_targetable_long, down, label = "suppressed")
  e$tf_genes <- character()
  e$tf_tiers <- e$tf_weights <- numeric()
  tf_file <- file.path(result,"4_mirna_scoring","scoring_inputs","active_tf_gene_tier_audit.csv")
  if (isTRUE(d$score_weights$n_active_tf_driver_genes > 0)) {
    a <- rb_csv(tf_file) %>% dplyr::filter(qualifies_for_tf_tier %in% TRUE)
    if (nrow(a) != d$score_weights$n_active_tf_driver_genes) stop("TF tier audit mismatch.")
    e$tf_genes <- a$tf_gene_key
    e$tf_tiers <- setNames(a$tf_tier_weight, a$tf_gene_key)
    e$tf_weights <- setNames(a$tf_activity_weight, a$tf_gene_key)
    paths <- c(paths, tf_audit = tf_file)
  }
  act <- d$activated_pathways
  lens <- vapply(act$leading_edge_raw, function(x)
    length(intersect(parse_gene_list(x), e$deg$gene_key)), integer(1))
  if (is.null(d$program_size_table) && any(lens == 0L & act$pathway_name %in% e$active_targetable_long$pathway_name))
    stop("Missing archived leading edges. Use live scoring inputs for membership-only pathways.")
  e$program_size_table <- if (!is.null(d$program_size_table)) d$program_size_table else
    data.frame(pathway_name=act$pathway_name,
                                    program_basis="leading_edge", program_size=lens)
  resource <- file.path(result, "5_robustness_validation", "ranking",
                        "miRNA_target_resource_sensitivity_topk_detail.csv")
  resources <- NULL
  if (file.exists(resource)) {
    resources <- rb_csv(resource)
    paths <- c(paths, resource_detail = resource)
  }
  # Summaries only. Use original experiment strings to distinguish an
  # unclassified evidence tier from an interaction with no reported assay.
  trace_file <- file.path(result,"4_mirna_scoring","top_candidates","top_miRNA_target_genes.csv")
  trace <- NULL
  if(file.exists(trace_file)) {
    tt <- rb_csv(trace_file)
    if(all(c("mirna_key","support_type","source_experiments") %in% names(tt))) {
      tt <- tt[tt$mirna_key %in% ref$mirna_key,]
      if (anyDuplicated(tt[c("mirna_key","target")])) stop("Duplicate target annotations.")
      trace <- tt %>% dplyr::filter(support_type=="unclassified") %>%
        dplyr::count(mirna_key,source_experiments,name="target_count") %>%
        dplyr::left_join(ref %>% dplyr::select(mirna_key,mirna,rank,n_unclassified_active_targets),
                         by="mirna_key")
      paths <- c(paths, target_annotations=trace_file)
    }
  }
  list(env=e, mt=mt, keep=keep, ref=ref, resources=resources,trace=trace,
       cutoff=as.numeric(d$settings$specificity_q_cutoff), paths=paths,
       run=unique(manifest$run_id), fallback=as.numeric(params[["S0_WEIGHT_FALLBACK"]]))
}
