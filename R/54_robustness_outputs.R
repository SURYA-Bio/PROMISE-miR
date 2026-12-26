rb_collect <- function(projects,root,results=file.path(projects,"results")) {
  collect <- function(i) {
    message("--- ",names(projects)[i]," ---")
    s <- rb_replay(projects[[i]],root,results[[i]])
    ans <- rb_diagnose(s)
    lapply(ans,function(a) if(NROW(a)) data.frame(dataset=names(projects)[i],a,check.names=FALSE))
  }
  all <- lapply(seq_along(projects),collect)
  setNames(lapply(names(all[[1]]),function(x) dplyr::bind_rows(lapply(all,"[[",x))),names(all[[1]]))
}
rb_export <- function(ans,out) {
  dir.create(file.path(out,"tables"),recursive=TRUE,showWarnings=FALSE)
  for (nm in names(ans)) if(nrow(ans[[nm]]))
    data.table::fwrite(ans[[nm]],file.path(out,"tables",paste0(nm,".csv")),na="NA")
  writeLines(capture.output(utils::sessionInfo()),file.path(out,"sessionInfo.txt"))
}

# The primary score functions are shared with the analysis. Each refit runs
# in a private environment, with its own copy of the archived study settings.
rb_build <- function(projects, results, root, out) {
  ans <- rb_collect(projects, root, results)
  rb_export(ans, out)
  if (!NROW(ans$resource_ranks))
    message("Resource ranks unavailable. Skipping the evidence-source plot.")
  rb_plots(ans)
}
