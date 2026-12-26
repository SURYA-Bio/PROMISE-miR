# Numerical and plot-object checks only. No input projects or exported graphics.
script <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
root <- dirname(dirname(normalizePath(script)))
source(file.path(root,"R","40_diagnostics.R"))
e <- diagnostic_env(root,"specificity")
fails <- function(expr) inherits(try(force(expr),silent=TRUE),"try-error")

# Three tested miRNAs, only two assigned priority ranks.
d <- data.frame(mirna_key=c("a","b","c"),mirna=c("a","b","c"),rank=c(1,2,NA),
  null_n_targets=c(100,50,12),null_z=c(3,2,1),null_z_uniform=c(3.6,1,0),
  null_exceedances=c(0,3,12),null_permutations=99,empirical_p_right=c(.01,.04,.13),
  empirical_fdr_right=c(.03,.06,.13),bh_family_size=3,null_background_size=210,
  null_degree_bins=2,null_background="target_database_universe")
bins <- data.frame(bin=1:2,n_genes=c(100L,110L),n_nonzero_scores=c(40L,60L),
                   fraction_nonzero=c(.4,6/11),mean_score=c(.12,.36))
prepare <- function(a=d,b=bins) e$sp_prepare(a,b,"test",.10,30L)
s <- prepare()
stopifnot(s$summary$ranked==2,s$summary$tested==3,s$summary$passing==2,
          identical(s$bins$relative_scored_count,c(1,1.5)),
          fails(prepare(transform(d,bh_family_size=2))),
          fails(prepare(transform(d,empirical_fdr_right=c(.02,.04,.13)))),
          fails(prepare(transform(d,null_exceedances=c(2,3,12)))),
          fails(prepare(b=transform(bins,n_nonzero_scores=c(5,60)))))
# Top-N screening retains the full BH denominator.
screen <- prepare(d[1:2,])
stopifnot(screen$summary$bh_family==3,screen$summary$tested==2)
p <- e$sp_plots(s)
stopifnot(length(p)==7,!anyDuplicated(names(p)),all(vapply(p,inherits,logical(1),"ggplot")),
          nrow(p$integrated_rank_vs_specificity$data)==2,nrow(p$empirical_p_distribution$data)==3,
          isTRUE(all.equal(p$bh_threshold$data$threshold,(1:3)*.1/3)))
for (plot in c(p,list(e$sp_trends(s$bins)))) invisible(ggplot2::ggplot_build(plot))
# Undefined z scores cannot remove a valid permutation P value from BH.
flat <- prepare(transform(d,null_z=NA_real_,null_z_uniform=NA_real_))
stopifnot(flat$summary$comparable_z==0,flat$summary$tested==3,
          is.null(e$sp_plots(flat)$matched_vs_uniform_z))
zero <- prepare(b=transform(bins,n_nonzero_scores=c(0,60),fraction_nonzero=c(0,6/11)))
stopifnot(all(is.na(zero$bins$relative_scored_count)))
stopifnot(identical(formals(diagnostic_save)$dpi,600L),
          identical(formals(diagnostics_run)$dpi,600L))
cat("Specificity regression tests passed.\n")