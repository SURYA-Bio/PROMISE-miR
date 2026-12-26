# Load one cache at a time. Combine only the small verified reports.
cmp_collect <- function(inputs, root) {
  parts <- lapply(seq_along(inputs$projects), function(i) {
    label <- names(inputs$projects)[i]
    message("--- ", label, " ---")
    s <- rb_replay(inputs$projects[[i]], root, inputs$results[[i]])
    x <- cmp_analyse(s, root)
    x$dataset_summary$panel <- inputs$slots[i]
    lapply(x, function(z) data.frame(dataset = label, z, check.names = FALSE))
  })
  ans <- setNames(lapply(names(parts[[1L]]), function(key)
    dplyr::bind_rows(lapply(parts, "[[", key))), names(parts[[1L]]))
  focus <- inputs$focus
  if (length(focus)) {
    pool <- ans$ranks[ans$ranks$dataset == focus$dataset, ]
    j <- match(focus$ids, pool$mirna_key)
    if (anyNA(j))
      warning("Unranked panel D candidates: ", paste(focus$ids[is.na(j)], collapse = ", "),
              ". They are recorded as unavailable.", call. = FALSE)
    ans$focus <- data.frame(requested_key = focus$ids, available = !is.na(j),
                            pool[j, ], row.names = NULL)
    ans$focus$dataset <- focus$dataset
  }
  ans
}

cmp_build <- function(projects, results, root, out, focus = NA_character_) {
  inputs <- cmp_inputs(projects, results, focus)
  ans <- cmp_collect(inputs, root)
  rb_export(ans, out)
  cmp_plots(ans)
}
