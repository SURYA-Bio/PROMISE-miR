# The matched-null results have their own testing population. Never join to
# the ranked table before computing summaries, the BH boundary or the histogram.
sp_prepare <- function(d, bins, label, cutoff, top_n) {
  need <- function(x, fields) {
    missing <- setdiff(fields, names(x))
    if (length(missing)) stop(label, " is missing: ", paste(missing, collapse=", "))
  }
  need(d, c("mirna_key","mirna","rank","null_n_targets","null_z","null_z_uniform",
            "null_degree_bins","null_exceedances","null_permutations","bh_family_size",
            "null_background_size","null_background","empirical_p_right","empirical_fdr_right"))
  need(bins, c("bin","n_genes","n_nonzero_scores","fraction_nonzero","mean_score"))
  m <- unique(d$bh_family_size)
  B <- unique(d$null_permutations)
  if (!nrow(d) || anyNA(d$mirna_key) || anyDuplicated(d$mirna_key) ||
      length(m)!=1L || !is.finite(m) || m<nrow(d) || m!=floor(m) ||
      length(B)!=1L || !is.finite(B) || B<1 ||
      !isTRUE(all(d$null_exceedances>=0 & d$null_exceedances<=B &
                  d$null_n_targets>0)) || length(unique(d$null_background))!=1L)
    stop("Inconsistent matched-null population for ", label)
  if (length(cutoff)!=1L || !is.finite(cutoff) || cutoff<0 || cutoff>1 ||
      length(top_n)!=1L || !is.finite(top_n) || top_n<1) stop("Invalid specificity settings.")
  # For a prespecified top-N screen, the omitted hypotheses count as P = 1.
  p <- (d$null_exceedances + 1) / (as.double(B) + 1)
  q <- stats::p.adjust(p, "BH", n=m)
  if (!isTRUE(all(abs(p-d$empirical_p_right)<1e-9 & abs(q-d$empirical_fdr_right)<1e-9)))
    stop("Permutation counts, empirical P values or full-family BH values disagree for ", label)
  if (!nrow(bins) || !identical(as.integer(bins$bin),seq_len(nrow(bins))) ||
      !isTRUE(all(bins$n_genes>0 & bins$n_nonzero_scores>=0 &
                  bins$n_nonzero_scores<=bins$n_genes & is.finite(bins$mean_score) &
                  abs(bins$fraction_nonzero - bins$n_nonzero_scores/bins$n_genes)<1e-8)) ||
      !isTRUE(all(d$null_degree_bins==nrow(bins) & d$null_background_size==sum(bins$n_genes))))
    stop("Degree bins disagree with the permutation background for ",label)
  if (any(d$rank<=0,na.rm=TRUE) || anyDuplicated(d$rank[!is.na(d$rank)]))
    stop("Invalid integrated ranks for ",label)
  d$hit <- d$empirical_fdr_right<=cutoff
  d$name <- sub("^hsa-","",d$mirna)
  bins$dataset <- label
  # Report zero denominators explicitly. A zero-count reference bin cannot
  # define a fold change and must not be replaced by a pseudocount.
  bins$relative_scored_count <- if (bins$n_nonzero_scores[1]>0)
    bins$n_nonzero_scores/bins$n_nonzero_scores[1] else NA_real_
  ok <- is.finite(d$null_z) & is.finite(d$null_z_uniform)
  median_z <- function(x) stats::median(x[is.finite(x)],na.rm=TRUE)
  summary <- data.frame(dataset=label, background=d$null_background[1],
    background_genes=sum(bins$n_genes), degree_bins=nrow(bins), permutations=B,
    tested=nrow(d), bh_family=m, ranked=sum(!is.na(d$rank)), cutoff=cutoff,
    passing=sum(d$hit), uniform_median=median_z(d$null_z_uniform),
    matched_median=median_z(d$null_z), uniform_above_3=sum(d$null_z_uniform>3,na.rm=TRUE),
    matched_above_3=sum(d$null_z>3,na.rm=TRUE), comparable_z=sum(ok),
    increased=sum(d$null_z[ok]>d$null_z_uniform[ok]), decreased=sum(d$null_z[ok]<d$null_z_uniform[ok]))
  list(d=d,bins=bins,summary=summary,label=label,top_n=as.integer(top_n),cutoff=cutoff)
}

sp_read <- function(result, label) {
  folder <- file.path(result,"5_robustness_validation","ranking")
  files <- c(null=file.path(folder,"miRNA_matched_target_set_null_model.csv"),
             bins=file.path(folder,"miRNA_matched_null_degree_bins.csv"),
             settings=file.path(result,"7_run_record","PROMISE_miR_run_parameters.tsv"))
  missing <- files[!file.exists(files)]
  if (length(missing)) stop("Missing specificity input: ",paste(missing,collapse=", "))
  read <- function(key) data.table::fread(files[[key]],data.table=FALSE,showProgress=FALSE)
  p <- read("settings")
  if (anyDuplicated(p$parameter)) stop("Ambiguous run parameters.")
  params <- setNames(p$value,p$parameter)
  if (!isTRUE(as.logical(params["RUN_MIRNA_MATCHED_TARGET_NULL"])))
    stop("The matched-null analysis was disabled for ",label)
  x <- sp_prepare(read("null"),read("bins"),label,as.numeric(params["PRIMARY_NULL_FDR"]),
                  as.integer(params["NULL_PLOT_TOP_N"]))
  if (!isTRUE(x$summary$permutations==as.numeric(params["N_TARGET_NULL_PERMUTATIONS"])))
    stop("Permutation count does not match the run record for ",label)
  x$files <- files
  x
}
