# Post hoc sensitivity diagnostics. All q values refer to the original fit.
rb_rho <- function(x,y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok)<2L || length(unique(x[ok]))<2L || length(unique(y[ok]))<2L) return(NA_real_)
  stats::cor(x[ok], y[ok], method="spearman")
}

rb_overlap <- function(a, metric, k) {
  # A deterministic tie break plus the full range of possible intersections.
  ord <- order(-metric, a$mirna_key, method="radix")
  threshold <- metric[ord[k]]
  in_top <- a$rank <= k
  higher <- metric > threshold
  eq <- metric == threshold
  need <- k-sum(higher)
  fixed <- sum(higher & in_top)
  data.frame(k=k, overlap=sum(in_top[ord[seq_len(k)]]),
             minimum=fixed+max(0L,need-sum(eq & !in_top)),
             maximum=fixed+min(need,sum(eq & in_top)),
             target_cutoff=threshold, tied_at_cutoff=sum(eq), selected_of_ties=need)
}

rb_scenario <- function(a,b,label,ks) {
  if (anyDuplicated(b$mirna_key) || !all(b$mirna_key %in% a$mirna_key))
    stop("Unexpected candidate membership in ",label)
  j <- match(a$mirna_key, b$mirna_key)
  new <- b$rank[j]
  data <- data.frame(mirna_key=a$mirna_key, scenario=label, baseline_rank=a$rank,
    alternative_rank=new, change=new-a$rank, eligible=!is.na(j),
    baseline_score=a$integrated_priority_score,
    alternative_score=b$integrated_priority_score[j])
  stats <- dplyr::bind_rows(lapply(ks,function(k) {
    selected <- a$rank<=k
    data.frame(scenario=label,k=k,baseline_n=nrow(a),alternative_n=nrow(b),
               n_no_longer_eligible=sum(is.na(j)), top_k_retained=sum(selected & !is.na(new) & new<=k),
               top_k_ineligible=sum(selected & is.na(new)), rho_shared=rb_rho(a$rank,new),
               median_abs_shift_in_top_k=if(any(selected & !is.na(new)))
                 median(abs(data$change[selected]),na.rm=TRUE) else NA_real_)
  }))
  list(detail=data, summary=stats)
}

rb_resource <- function(s) {
  t <- s$resources
  if (!NROW(t)) return(NULL)
  rb_require(t, c("mirna_key","mirna","primary_rank","subset_rank","resource_subset",
                 "subset_absent","subset_candidate_count"), "Target resource results")
  a <- s$ref
  j <- match(t$mirna_key, a$mirna_key)
  if (anyNA(j) || any(a$rank[j]!=t$primary_rank) ||
      anyDuplicated(t[c("mirna_key","resource_subset")]) ||
      any(t$subset_rank[t$resource_subset=="all_combined"] != t$primary_rank[t$resource_subset=="all_combined"]))
    stop("Resource sensitivity table is inconsistent with the reference ranking.")
  t$subset_rank[t$subset_absent %in% TRUE] <- NA_integer_
  t[,c("mirna_key","mirna","primary_rank","resource_subset","subset_candidate_count",
       "subset_rank","subset_absent")]
}

rb_diagnose <- function(s) {
  a <- s$ref
  checks <- rb_check(a,rb_fit(s))
  message("Baseline confirmed for ", nrow(a)," candidates.")
  n <- nrow(a)
  ks <- sort(unique(pmin(n, c(10L,25L,50L,100L))))
  lead <- a$rank <= 25L
  dominant <- rb_mode(a$top_targeted_pathway[lead])
  if (is.na(dominant)) stop("No eligible pathway among the leading candidates.")
  matches <- a$top_targeted_pathway %in% dominant
  pass <- !is.na(a$specificity_q) & a$specificity_q<=s$cutoff
  decile <- unname(quantile(a$n_targets_universe, .9))
  sizes <- a$n_targets_universe
  summary <- data.frame(run_id=s$run,n_ranked=n,
    rho_count_priority=rb_rho(sizes,a$integrated_priority_score),
    largest_decile_threshold=decile,top_n=sum(lead),
    top_n_in_largest_decile=sum(lead & sizes>=decile),
    omitted_pathway=dominant, top_n_with_pathway_first=sum(lead & matches),
    baseline_cutoff=s$cutoff,baseline_pass=sum(pass),pass_with_pathway_first=sum(pass & matches),
    activated_links_removed=sum(s$env$active_targetable_long$pathway_name==dominant),
    eligible_pairs=sum(s$keep),unclassified_pairs_removed=sum(s$keep & s$mt$is_unclassified),
    fallback_base_weight=s$fallback)
  by_count <- lapply(c("n_targets_universe","n_active_pathway_targets"),function(col) {
    dplyr::bind_rows(lapply(ks,function(k) data.frame(comparator=col,rb_overlap(a,a[[col]],k))))
  })
  # Fixed original expression and TF evidence, fixed remaining pathway weights.
  # An omitted pathway removes its links, never the genes from other programs.
  x <- rb_scenario(a,rb_fit(s,drop_pathway=dominant),"omit_pathway",ks)
  y <- rb_scenario(a,rb_fit(s,drop_unclassified=TRUE),"omit_unclassified",ks)
  detail <- a %>% dplyr::transmute(mirna,mirna_key,baseline_rank=rank,
       priority=integrated_priority_score,baseline_specificity_q=specificity_q,
       n_targets_universe,n_active_pathway_targets,n_unclassified_active_targets,
       top_targeted_pathway,
       count_rank=match(mirna_key, mirna_key[order(-sizes,mirna_key,method="radix")]),
       rank_without_pathway=x$detail$alternative_rank, rank_without_unclassified=y$detail$alternative_rank,
       shift_without_pathway=x$detail$change,shift_without_unclassified=y$detail$change)
  list(dataset_summary=summary,baseline_verification=checks,
       overlap=dplyr::bind_rows(by_count),sensitivity=dplyr::bind_rows(x$summary,y$summary),
       candidates=detail,alternative_scores=dplyr::bind_rows(x$detail,y$detail),
       resource_ranks=rb_resource(s), unclassified_assays=s$trace,
       input_checksums=data.frame(role=names(s$paths),filename=basename(s$paths),
                                  sha256=vapply(s$paths,rb_sha,character(1)),row.names=NULL))
}
