# A project is identified by its folder, not by the dataset ID stored in a run.
# One study is analysed per call. The alternative rankings and the sensitivity
# refits are all within-study; nothing is combined across datasets.
cmp_inputs <- function(projects, results, focus = NA_character_) {
  if (length(projects) != 1L || length(results) != 1L)
    stop("The method comparison analyses one study per run.")
  projects <- setNames(normalizePath(projects, winslash = "/", mustWork = TRUE), names(projects))
  results <- normalizePath(results, winslash = "/", mustWork = TRUE)
  label <- names(projects)
  if (is.null(label) || anyNA(label) || !nzchar(diagnostic_slug(label)))
    stop("Supply one project with a usable dataset label.")
  focus_list <- list()
  if (length(focus) == 1L && !is.na(focus) && nzchar(focus)) {
    ids <- normalize_mirna_key(strsplit(focus, ";", fixed = TRUE)[[1L]])
    if (any(!nzchar(ids)) || anyDuplicated(ids) || length(ids) > 8L)
      stop("Use one to eight distinct mature miRNA names separated by semicolons.")
    focus_list <- list(dataset = label, ids = ids)
  }
  list(projects = projects, results = results, slots = "A", focus = focus_list)
}

# The same candidate set is used for all three methods. Construct the gene
# universe BEFORE filtering by candidate rank, including every gated target.
cmp_counts <- function(s) {
  a <- s$ref
  pairs <- s$mt[s$keep, c("mirna_key", "target")]
  genes <- unique(pairs$target)
  up <- intersect(genes, s$env$gene_weight_up$gene_key)
  pos <- match(pairs$mirna_key, a$mirna_key)
  n <- tabulate(pos, nbins = nrow(a))
  k <- tabulate(pos[pairs$target %in% up], nbins = nrow(a))
  rb_require(a, c("n_up_targets", "n_targets_universe"), "Primary ranking")
  if (!length(genes) || anyNA(c(n,k,a$n_up_targets,a$n_targets_universe)) ||
      any(n != a$n_targets_universe) || any(k != a$n_up_targets))
    stop("Background or upregulated target counts disagree with the primary ranking.")
  list(N = length(genes), K = length(up), n = n, k = k)
}
