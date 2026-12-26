# Write specificity tables and return one plot object per output file.
sp_build <- function(projects,results,out) {
  studies <- lapply(seq_along(results), function(i) sp_read(results[[i]],names(projects)[i]))
  collect <- function(key) data.table::rbindlist(lapply(studies,"[[",key),use.names=TRUE)
  bins <- collect("bins")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  data.table::fwrite(collect("summary"),file.path(out,"specificity_summary.csv"))
  data.table::fwrite(bins,file.path(out,"degree_bins.csv"))
  inputs <- lapply(studies,function(s) data.frame(dataset=s$label,role=names(s$files),
      filename=basename(s$files),sha256=vapply(s$files,diagnostic_sha,character(1))))
  data.table::fwrite(data.table::rbindlist(inputs),file.path(out,"input_checksums.csv"))
  plots <- list()
  for (s in studies) {
    one <- sp_plots(s)
    names(one) <- paste0(names(one),"_",diagnostic_slug(s$label))
    plots <- c(plots,one)
  }
  same_grid <- length(studies)==1L || identical(studies[[1]]$bins$bin,studies[[2]]$bins$bin)
  if (same_grid && all(is.finite(bins$relative_scored_count))) {
    plots$relative_scored_genes <- sp_trends(as.data.frame(bins))
  } else {
    message("Relative counts unavailable. Check the bin grids and nonzero counts in bin 1.")
  }
  plots
}