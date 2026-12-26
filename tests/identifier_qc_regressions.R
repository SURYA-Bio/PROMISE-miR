args <- grep("^--file=", commandArgs(FALSE), value = TRUE)
root <- dirname(dirname(normalizePath(sub("^--file=", "", args[1]))))
source(file.path(root, "R", "03_helpers.R"))

labels <- c(" CAND1 ", "CAND1.11", "3.8-1.4", "3.8-1.5", "A|B", NA)
expected <- c("CAND1", "CAND1.11", "3.8-1.4", "3.8-1.5", "A|B", NA)
failures <- character()
check <- function(name, expr) {
  passed <- tryCatch(isTRUE(force(expr)), error = function(e) FALSE)
  if (!passed) failures <<- c(failures, name)
}
check("literal symbol keys survive ranking imports", identical(p3_clean_gene_symbol(labels), expected))
check("distinct standardized distances survive within a group",
      isTRUE(all.equal(standardize_centroid_distances(c(1, 3, 5)), c(-1, 0, 1))))
check("single-distance and zero-variance groups are defined",
      identical(standardize_centroid_distances(2), 0) &&
      identical(standardize_centroid_distances(c(2, 2)), c(0, 0)))
check("missing distances retain their missing status",
      identical(standardize_centroid_distances(c(1, NA, 1)), c(0, NA_real_, 0)))
if (length(failures)) stop(paste(failures, collapse = "\n"), call. = FALSE)
cat("4 identifier and PCA regression checks passed\n")
