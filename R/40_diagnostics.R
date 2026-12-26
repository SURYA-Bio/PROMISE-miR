# Optional analyses consume finalized outputs. No data flow back into scoring.
diagnostic_slug <- function(label) {
  gsub("^_+|_+$","",gsub("[^A-Za-z0-9.-]+","_",label))
}
diagnostic_sha <- function(path) {
  con <- file(path,"rb")
  on.exit(close(con))
  as.character(openssl::sha256(con))
}

# One graphics device for each plot. No combined figures or preview files.
diagnostic_save <- function(plots,dir,dpi=600L,save_pdf=TRUE) {
  if (!length(plots) || anyDuplicated(names(plots))) stop("Invalid diagnostic plot list.")
  dir.create(dir,recursive=TRUE,showWarnings=FALSE)
  draw <- function(p,path,width,height,vector) {
    if (vector) {
      grDevices::cairo_pdf(path,width=width,height=height,pointsize=10,bg="white")
    } else {
      ragg::agg_png(path,width=width,height=height,units="in",res=dpi,
                    pointsize=10,background="white")
    }
    on.exit(grDevices::dev.off())
    if (is.function(p)) p() else print(p)
  }
  if (save_pdf) dir.create(file.path(dir,"pdf"),showWarnings=FALSE)
  for (key in names(plots)) {
    p <- plots[[key]]
    width <- if (is.function(p)) 5.9 else 7
    height <- if (is.function(p)) 4.65 else 5.2
    if (startsWith(key,"lowest_empirical_p_by_z")) height <- max(height,1.6+.215*nrow(p$data))
    draw(p,file.path(dir,paste0(key,".png")),width,height,FALSE)
    if (save_pdf) draw(p,file.path(dir,"pdf",paste0(key,".pdf")),width,height,TRUE)
  }
  invisible(NULL)
}

# Load only the requested analysis. The same module list records its checksums.
diagnostic_modules <- function(mode) {
  replay <- c("50_robustness_inputs.R", "51_robustness_refits.R", "52_robustness_analysis.R")
  switch(mode,
    comparison = c(replay, "54_robustness_outputs.R", "60_comparison_inputs.R",
                   "61_comparison_analysis.R", "62_comparison_figures.R", "63_comparison_outputs.R"),
    specificity = c("41_specificity_inputs.R", "42_specificity_figures.R",
                    "43_specificity_outputs.R"),
    robustness = c(replay, "53_robustness_figures.R",
                   "54_robustness_outputs.R"),
    stop("Unknown diagnostic mode: ", mode)
  )
}

diagnostic_env <- function(root, mode) {
  code <- file.path(root, "R")
  e <- new.env(parent = environment(diagnostic_env))
  if (mode %in% c("robustness", "comparison")) {
    e[["%>%"]] <- dplyr::"%>%"
    sys.source(file.path(code, "03_helpers.R"), envir = e)
  }
  for (m in diagnostic_modules(mode)) sys.source(file.path(code, m), envir = e)
  e
}

diagnostics_run <- function(projects,out,root,results=file.path(projects,"results"),
                            mode=c("specificity","robustness","comparison"),dpi=600L,save_pdf=TRUE,
                            focus_mirnas=NA_character_) {
  mode <- match.arg(mode)
  if (!length(projects) || length(projects)>2L || length(results)!=length(projects) ||
      is.null(names(projects)) || anyNA(names(projects)) ||
      any(!nzchar(diagnostic_slug(names(projects)))) ||
      anyDuplicated(tolower(diagnostic_slug(names(projects)))) ||
      anyDuplicated(normalizePath(results,mustWork=TRUE)))
    stop("Supply one or two distinct projects with unique dataset labels.")
  if (file.exists(out)) stop("Output already exists. Choose a new directory: ",out)
  if (length(dpi)!=1L || !is.finite(dpi) || dpi<=0 || dpi!=floor(dpi))
    stop("The figure DPI must be a positive integer.")
  packages <- c("data.table", "openssl", "ragg",
                if (mode != "specificity") c("dplyr","tidyr","tibble"),
                if (mode != "robustness") c("ggplot2","ggrepel"))
  bad <- packages[!vapply(packages,requireNamespace,logical(1),quietly=TRUE)]
  if (length(bad)) stop("Install missing packages: ",paste(bad,collapse=", "))
  if (save_pdf && !capabilities("cairo")) {
    warning("Cairo unavailable. Only PNG files will be saved.")
    save_pdf <- FALSE
  }
  local <- diagnostic_env(root,mode)
  if (!dir.exists(dirname(out))) dir.create(dirname(out),recursive=TRUE)
  stage <- tempfile(pattern=paste0(".",mode,"_"),tmpdir=dirname(out))
  if (!dir.create(stage)) stop("Cannot stage diagnostic output.")
  on.exit(if(dir.exists(stage)) message("Incomplete diagnostics retained at ",stage),add=TRUE)
  plots <- switch(mode,
    specificity = local$sp_build(projects,results,stage),
    robustness = local$rb_build(projects,results,root,stage),
    comparison = local$cmp_build(projects,results,root,stage,focus_mirnas))
  diagnostic_save(plots,file.path(stage,"figures"),dpi,save_pdf)
  sources <- c("40_diagnostics.R",
               if (mode != "specificity") c("03_helpers.R", "06_scoring_core.R"),
               if (mode == "comparison") "07_ranking_helpers.R",
               diagnostic_modules(mode))
  data.table::fwrite(data.frame(file=sources,sha256=vapply(file.path(root,"R",sources),
    diagnostic_sha,character(1))),file.path(stage,"code_checksums.csv"))
  writeLines(capture.output(utils::sessionInfo()),file.path(stage,"sessionInfo.txt"))
  data.table::fwrite(data.frame(plot=names(plots),dpi=dpi,pdf=save_pdf),
                     file.path(stage,"plot_manifest.csv"))
  if (file.exists(out) || !file.rename(stage,out)) stop("Could not publish to ",out)
  message("Wrote ",length(plots)," separate ",mode," plots to ",out)
  invisible(out)
}

# The normal pipeline registers figures and analysis records in the standard
# locations. In overwrite mode, do not treat old diagnostics as current files.
pipeline_diagnostics <- function(root,project,results,label,modes,dpi,save_pdf,register,log_fn,
                                 focus_mirnas=NA_character_) {
  for (mode in modes) {
    tryCatch({
      if (!nzchar(diagnostic_slug(label))) label <- "Study"
      parent <- file.path(results,"5_robustness_validation","ranking")
      if (!dir.exists(parent)) dir.create(parent,recursive=TRUE)
      job <- tempfile(pattern=paste0("promise_",mode,"_"))
      diagnostics_run(setNames(project,label),job,root,results,mode,dpi,save_pdf,
                      focus_mirnas=focus_mirnas)
      src <- list.files(job,recursive=TRUE)
      dst <- ifelse(startsWith(src,"figures/"),
        file.path(results,"6_figures","5_robustness",mode,substring(src,9)),
        file.path(parent,mode,src))
      for (dir in unique(dirname(dst))) dir.create(dir,recursive=TRUE,showWarnings=FALSE)
      for (i in seq_along(src)) {
        from <- file.path(job,src[i])
        if (!file.copy(from,dst[i],overwrite=TRUE)) stop("Could not write ",dst[i])
        register(dst[i])
      }
      log_fn(paste("Completed",mode,"diagnostics at",dpi,"dpi."))
    }, error=function(e) {
      msg <- paste("Additional",mode,"diagnostics incomplete:",conditionMessage(e))
      log_fn(msg)
      warning(msg,call.=FALSE)
    })
  }
}