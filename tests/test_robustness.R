# No biological input files needed. Rscript tests/test_robustness.R
script <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
root <- dirname(dirname(normalizePath(script)))
source(file.path(root,"R","40_diagnostics.R"))
for (f in diagnostic_modules("robustness")) source(file.path(root, "R", f))
expect_error <- function(expr, pattern) {
  e <- tryCatch({force(expr); NULL},error=identity)
  stopifnot(inherits(e,"error"),grepl(pattern,conditionMessage(e),fixed=TRUE))
}
stopifnot(rb_mode(c("Z","A",NA,"Z","A"))=="A", is.na(rb_mode(character())))
stopifnot(is.na(rb_rho(c(1,1),c(1,2))),rb_rho(1:4,4:1)< -0.99999)
a <- data.frame(mirna_key=c("b","z","a","x"),rank=1:4,integrated_priority_score=(4:1)/4)
t <- rb_overlap(a,c(4,3,3,0),2L)
stopifnot(t$overlap==1L,t$minimum==1L,t$maximum==2L)
b <- a[c(3,1),]; b$rank<-1:2
q <- rb_scenario(a,b,"fixture",c(2,4))
stopifnot(q$summary$top_k_retained[1]==1L,q$summary$top_k_ineligible[1]==1L,
          is.na(q$detail$alternative_rank[2]),q$detail$change[3]==-2)
for (x in c("n_targets_universe","n_active_pathway_targets","program_opposition_raw",
            "mechanistic_depth_raw","mechanistic_breadth_raw","validated_bonus_raw",
            "protective_penalty_raw")) a[[x]] <- 1
stopifnot(all(rb_check(a,a[4:1,])$max_abs_error==0))
b <- a; b$rank <- rev(b$rank)
expect_error(invisible(capture.output(rb_check(a,b))),"reconstruction failed")
expect_error(rb_check(a,a[-2,]),"membership")
expect_error(diagnostics_run(c(D=root),tempdir(),root,results=root),"Output already exists")
expect_error(diagnostics_run(c(D=root,D=root),"unused",root,results=c(root,root)),"distinct")
# A shared gene remains in the other pathway. Removing unclassified pairs
# filters both inventories. Failure must never contaminate subsequent fits.
e <- new.env()
e$active_targetable_long <- data.frame(gene_key=c("g","g"),pathway_name=c("X","Y"))
e$program_size_table <- data.frame(pathway_name=c("X","Y"),program_size=1)
e$build_gene_tier_table <- function(x,...) x
e$score_mirnas <- function(x,label,total_target_tbl) {
  if(label=="omit_pathway") {
    stopifnot(identical(e$gene_tier_tbl$pathway_name,"Y"),nrow(e$program_size_table)==1L,
              identical(e$gene_tier_tbl$gene_key,"g"),nrow(x)==2L)
    stop("synthetic failure after tier rebuild")
  }
  if(label=="omit_unclassified") {
    stopifnot(nrow(total_target_tbl)==2L,nrow(x)==1L,nrow(e$gene_tier_tbl)==2L)
  }
  NULL
}
s <- list(env=e,mt=data.frame(is_unclassified=c(TRUE,FALSE,FALSE)),keep=c(TRUE,TRUE,FALSE))
expect_error(rb_fit(s,"X"),"synthetic failure")
stopifnot(nrow(e$active_targetable_long)==2L,is.null(e$gene_tier_tbl),
          nrow(e$program_size_table)==2L,nrow(rb_fit(s,drop_unclassified=TRUE))==0L)
expect_error(rb_fit(s,"X",TRUE),"one valid factor")
expect_error(rb_fit(s,"missing"),"one valid factor")
cat("Robustness regression tests passed.\n")
