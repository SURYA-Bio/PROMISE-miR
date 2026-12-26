# Runs every test file in tests/ and reports which passed.
#   Rscript tests/run_all_tests.R
# Each file is run in its own R process; exit status is 1 if any file fails.
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args, value = TRUE)[1])))
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
files <- c("run_tests.R",                       # helpers, registry, runtime regressions
           "benchmark_regressions.R", "ranking_diagnostics_regressions.R",
           "identifier_qc_regressions.R", "test_robustness.R", "test_specificity.R", "test_comparison.R",
           "test_target_evidence.R",             # evidence classifier, --args-file, results guard
           "test_matched_null.R")                # degree-matched null (about 15 s)
status <- vapply(files, function(f) {
  cat("\n==== ", f, "\n", sep = "")
  system2(rscript, shQuote(file.path(here, f)))
}, integer(1))
cat("\n", sum(status == 0L), " of ", length(files), " test files passed",
    if (any(status != 0L)) paste0("; failed: ", paste(files[status != 0L], collapse = ", ")) else "",
    "\n", sep = "")
quit(status = as.integer(any(status != 0L)))
