# Shared scoring. Input environments are isolated per run. Only the working
# copy of links and tiers is changed, and it is restored after every fit.
rb_mode <- function(x) {
  x <- x[!is.na(x) & nzchar(x)]
  if (!length(x)) return(NA_character_)
  t <- table(x)
  sort(names(t)[t==max(t)], method="radix")[1L]
}
rb_fit <- function(s, drop_pathway=NULL, drop_unclassified=FALSE) {
  e <- s$env
  links <- e$active_targetable_long
  sizes <- e$program_size_table
  tiers <- e$gene_tier_tbl
  on.exit({
    e$active_targetable_long <- links
    e$program_size_table <- sizes
    e$gene_tier_tbl <- tiers
  })
  label <- "baseline"
  if (!is.null(drop_pathway)) {
    if (drop_unclassified || !drop_pathway %in% links$pathway_name)
      stop("Each fit must remove one valid factor.")
    e$active_targetable_long <- links[links$pathway_name != drop_pathway, , drop=FALSE]
    e$program_size_table <- sizes[sizes$pathway_name != drop_pathway, , drop=FALSE]
    label <- "omit_pathway"
  }
  e$gene_tier_tbl <- e$build_gene_tier_table(
    e$active_targetable_long, e$gene_weight_up, label="activated",
    active_tf_genes=e$tf_genes, active_tf_tiers=e$tf_tiers, active_tf_weights=e$tf_weights,
    deg_all_tbl=e$deg)
  full <- s$mt
  take <- s$keep
  if (drop_unclassified) {
    label <- "omit_unclassified"
    eligible <- !full$is_unclassified
    full <- full[eligible, ,drop=FALSE]
    take <- take[eligible]
  }
  message("Scoring ", label, " (", sum(take), " eligible pairs) ...")
  sc <- e$score_mirnas(full[take, ,drop=FALSE], label=label, total_target_tbl=full)
  if (is.null(sc)) return(data.frame(mirna_key=character(), rank=integer(), integrated_priority_score=numeric()))
  sc %>% dplyr::arrange(dplyr::desc(integrated_priority_score),
     dplyr::desc(program_opposition_score_0_1),dplyr::desc(program_opposition_raw),mirna_key) %>%
    dplyr::mutate(rank=dplyr::row_number())
}
rb_check <- function(a,b) {
  if (!nrow(a) || anyDuplicated(b$mirna_key) || !setequal(a$mirna_key,b$mirna_key))
    stop("Baseline reconstruction changed candidate membership. No sensitivity results can be released.")
  j <- match(a$mirna_key,b$mirna_key)
  columns <- c("n_targets_universe","n_active_pathway_targets","program_opposition_raw",
               "mechanistic_depth_raw","mechanistic_breadth_raw","validated_bonus_raw",
               "protective_penalty_raw","integrated_priority_score","rank")
  err <- sapply(columns, function(x) max(abs(a[[x]] - b[[x]][j])))
  if (any(!is.finite(err)) || any(err > 1e-12)) {
    print(err)
    stop("Baseline reconstruction failed. Check settings, input files and run version.")
  }
  data.frame(component=columns,max_abs_error=unname(err), n=nrow(a))
}
