#!/usr/bin/env Rscript
# Run only the requested diagnostics against existing projects.
args <- commandArgs(trailingOnly=TRUE)
if (!length(args) || "--help" %in% args) {
  cat("Rscript tools/run_diagnostics.R NEW_DIR LABEL=PROJECT_DIR [LABEL2=PROJECT_DIR2]\n",
      "  [--mode=all|both|specificity|robustness|comparison] [--figure-dpi=600] [--save-pdf=true|false]\n",
      "  [--focus-mirnas=NAME;NAME]  'both' keeps the two v1.5.0 diagnostics.\n",
      "Use one labelled project root containing results/ (comparison accepts exactly one).\n",
      "Quote paths with spaces.\n",sep="")
  quit(status=if(length(args)) 0L else 1L)
}
root <- dirname(dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1]))))
source(file.path(root,"R","40_diagnostics.R"))
flags <- args[startsWith(args,"--")]
args <- args[!startsWith(args,"--")]
if (length(args)<2L || length(args)>3L || any(!grepl("^[^=]+=.+$",args[-1L])))
  stop("Supply a new output directory followed by one or two LABEL=PROJECT_DIR arguments.")
if (any(!grepl("^--(mode|figure-dpi|save-pdf|focus-mirnas)=.+$",flags)) ||
    anyDuplicated(sub("=.*$","",flags))) stop("Invalid or duplicate option. See --help.")
get_option <- function(key,default) {
  item <- flags[startsWith(flags,paste0("--",key,"="))]
  if (length(item)) sub("^[^=]*=","",item) else default
}
mode <- get_option("mode","all")
focus <- get_option("focus-mirnas",NA_character_)
if (identical(focus, "NA")) focus <- NA_character_
dpi <- suppressWarnings(as.numeric(get_option("figure-dpi","600")))
pdf_flag <- tolower(get_option("save-pdf","true"))
if (!pdf_flag %in% c("true","false") || !mode %in% c("all","both","specificity","robustness","comparison"))
  stop("Invalid --mode or --save-pdf. See --help.")
if (file.exists(args[1])) stop("Choose a new output directory: ",args[1])
projects <- setNames(sub("^[^=]+=","",args[-1L]),sub("=.*$","",args[-1L]))
modes <- switch(mode, all = c("specificity","robustness","comparison"),
                both = c("specificity","robustness"), mode)
for (part in modes)
  diagnostics_run(projects,file.path(args[1],part),root,mode=part,dpi=dpi,save_pdf=pdf_flag=="true",
                  focus_mirnas=focus)