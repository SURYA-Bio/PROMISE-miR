# Synthetic tests of S9 statistics, project selection, refit isolation and output.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
root <- dirname(dirname(normalizePath(script)))
source(file.path(root, "R", "40_diagnostics.R"))
e <- diagnostic_env(root, "comparison")
fails <- function(x) inherits(try(force(x), silent=TRUE), "try-error")

# 4 upregulated genes among 12 annotated genes, two successes in three draws.
z <- e$cmp_statistics(list(N=12L, K=4L, n=c(3,3,1), k=c(2,2,0)), c("b","a","c"))
stopifnot(isTRUE(all.equal(10^(-z$minus_log10_enrichment_tail[1]),
                           (choose(4,2)*8 + choose(4,3))/choose(12,3))),
          identical(z$count_rank, c(2L,1L,3L)),
          identical(z$enrichment_rank, c(2L,1L,3L)),
          z$minus_log10_enrichment_tail[3] == 0,
          fails(e$cmp_order(1:2, c("a","a"))),
          fails(e$cmp_statistics(list(N=12, K=4, n=1, k=2), "a")))
stopifnot(is.finite(e$cmp_statistics(list(N=20000, K=2000, n=2000, k=2000),
                                   "a")$minus_log10_enrichment_tail))

# A gene annotated only for a non-ranked miRNA is still in the background.
s <- list(ref=data.frame(mirna_key=c("a","b"), n_up_targets=c(1L,0L),
                         n_targets_universe=c(2L,1L)),
          mt=data.frame(mirna_key=c("a","a","b","c","c"), target=c("X","Y","Y","Z","W")),
          keep=c(TRUE,TRUE,TRUE,TRUE,FALSE), env=new.env())
s$env$gene_weight_up <- data.frame(gene_key=c("X","Z","W"))
counts <- e$cmp_counts(s)
stopifnot(counts$N==3, counts$K==2)
s$ref$n_up_targets[1] <- 2
stopifnot(fails(e$cmp_counts(s)))

# Even a failed refit must restore all TF inputs.
s$env$tf_genes <- "A"
s$env$tf_tiers <- c(A=1.25)
s$env$tf_weights <- c(A=.6)
e$rb_fit <- function(x) {
  if (length(x$env$tf_genes) || length(x$env$tf_tiers) || length(x$env$tf_weights)) return(FALSE)
  stop("planned failure")
}
stopifnot(fails(e$cmp_without_tf(s)), identical(s$env$tf_genes, "A"),
          identical(s$env$tf_tiers,c(A=1.25)), identical(s$env$tf_weights,c(A=.6)))

# One study per run. A second project is refused. Focus miRNAs are optional.
tmp <- tempfile()
dir.create(tmp)
projects <- c(first=file.path(tmp,"First"),second=file.path(tmp,"Second"))
results <- file.path(projects,"results")
for (path in results) dir.create(file.path(path,"7_run_record","objects"),recursive=TRUE)
inputs <- e$cmp_inputs(projects[2],results[2],"miR-1-3p")
stopifnot(length(inputs$projects)==1L,inputs$slots=="A",inputs$focus$ids=="mir-1-3p",
          inputs$focus$dataset=="second",is.null(inputs$plan))
stopifnot(length(e$cmp_inputs(projects[2],results[2])$focus)==0L,
          fails(e$cmp_inputs(projects,results,NA_character_)),
          fails(e$cmp_inputs(projects[2],results[2],
                             paste(rep("miR-1-3p",9),collapse=";"))))

one <- data.frame(mirna=c("hsa-miR-1-3p","hsa-miR-2-3p","hsa-miR-3-3p"),
                  mirna_key=c("a","b","c"), primary_rank=1:3,mrna_only_rank=3:1,z,
                  no_tf_promotion_rank=3:1,no_support_bonus_rank=c(2,3,1))
o <- e$cmp_overlap(one,1:3)
stopifnot(nrow(o)==12L,all(o$overlap[o$k==3L]==3L),all(o$minimum<=o$overlap),
          all(o$overlap<=o$maximum))
ans <- list(ranks=data.frame(dataset="A1",one),overlap=data.frame(dataset="A1",o),
            dataset_summary=data.frame(dataset="A1",panel="A",ranked=3L))
ans$focus <- data.frame(requested_key="a",available=TRUE,ans$ranks[1,])
plots <- e$cmp_plots(ans)
stopifnot(identical(names(plots)[1],"S9A_rank_comparison_A1"),
          identical(substr(names(plots),1,3),c("S9A","S9C","S9D","S9E","S9F")))
diagnostic_save(plots,tmp,96L,FALSE)
stopifnot(length(list.files(tmp,"[.]png$"))==5L)
cat("Comparison regression tests passed.\n")
