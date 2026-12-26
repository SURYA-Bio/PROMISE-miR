# Specificity, robustness and ranking comparisons in v2.0.1

All diagnostics use the numbered R modules. After saving the primary results, `R/37_final_outputs.R` calls `R/40_diagnostics.R`. Modules 41–43 check specificity, modules 50–54 analyse robustness, and modules 60–63 produce the ranking comparisons and sensitivity plots for S9. Each plot is a separate file.

## Standard run

Run from the folder containing `run_PROMISE_miR.R`. Use your project settings as usual. For example, these commands run the two configured projects from their inputs.

```sh
Rscript run_PROMISE_miR.R --args-file config/CRC_New.args
Rscript run_PROMISE_miR.R --args-file config/PDAC.args
```

All three diagnostics are enabled by default. The figure directory is `results/6_figures/5_robustness/`. Tables, input and code checksums, plot manifests and session details appear under `results/5_robustness_validation/ranking/`. Each directory contains a subfolder for each completed analysis named `specificity`, `robustness` or `comparison`. Review the log and manifest if a diagnostic is incomplete. A failed comparison leaves the saved primary outputs intact.

* PNG files default to 600 dpi. Use `--figure-dpi=600` to set this explicitly or `--save-pdf=false` to disable vector copies.
* To disable individual diagnostics, use `--run-specificity-plots=false`, `--run-ranking-robustness=false` or `--run-ranking-comparison=false`.
* Use `--focus-mirnas=NAME;NAME` to highlight up to eight mature miRNA names in panel D. Omit it to leave that panel out. Each run analyses the current study only; the comparison never combines datasets.

Each run produces the method comparisons for its own study, using that study's background and settings. No other project is read, and no files are written outside the current project. To present two studies side by side, run each project separately and combine the exported `ranks.csv` and `overlap.csv` tables when assembling the figure. Check the run ID in `comparison/tables/dataset_summary.csv`.

## Reuse completed analyses

Choose an unused destination and supply one labelled project root with a completed `results/` folder. This command creates the S9 plots and their tables for that study without repeating differential expression, pathway analysis or permutations.

```sh
Rscript tools/run_diagnostics.R S9_run PDAC=/path/to/PDAC --mode=comparison --focus-mirnas="miR-24-3p;miR-124-3p;miR-193b-3p"
```

The output is in `S9_run/comparison/figures/` and `S9_run/comparison/tables/`. The comparison mode accepts exactly one project; specificity and robustness still accept one or two. Omitting `--mode` runs all three analyses. Use `--mode=both` for the specificity and robustness diagnostics only, or select `--mode=specificity`, `--mode=robustness` or `--mode=comparison`. Quote paths containing spaces.

For robustness and comparison, retain the matching target cache and archived run files. The loader checks the cache checksum, the agreement between the published CSV and the saved R object, and the reconstruction of the original scores and ranks. It stops the diagnostic if these checks fail. The package lockfile lists the dependencies. Use R 4.4 or a compatible installation with data.table, dplyr, tibble, tidyr, openssl, ggplot2, ggrepel and ragg. PDF export uses Cairo.

## Supplementary Figure S9

| Panel | What the plot shows |
| --- | --- |
| A | The first ten candidates in this study by PROMISE-miR rank and their positions by target count and enrichment. |
| B | Not produced. Panel letters A and C-F are used; run the second study separately for its own panel A. |
| C | The number shared between the original and each alternative top 10, 25, 50 and 100, within each study. |
| D | Ranks of the miRNAs given in `--focus-mirnas` across all three methods. The horizontal axis is logarithmic. |
| E | The original top 25 after removing the extra weight given to active transcription factors. Expression and pathway evidence still count. The separate regulator term is held fixed. |
| F | The original top 25 after removing only the additive functional support bonus. Interaction-level confidence weights are retained. |

**Ranking comparisons.** All three methods order the same eligible miRNAs within each study. The background comprises distinct target genes remaining after the original measurement and target filters, before restricting to ranked miRNAs. Upregulated genes have positive shrunken log fold change and adjusted P at or below the saved `DEG_FDR_FOR_TARGETS`. The count method orders candidates by the number of distinct upregulated targets. The enrichment method orders candidates by the upper tail of the hypergeometric distribution, computed on the log scale. With N background genes, K upregulated genes, n targets for the miRNA and k upregulated targets, the tail is `phyper(k - 1, K, N - K, n, lower.tail = FALSE)`.

Ties in the alternatives are resolved by miRNA key. The minimum and maximum possible overlap across tied cutoffs are reported in `overlap.csv`. These comparisons measure agreement between methods. They cannot establish predictive superiority or clinical efficacy. The enrichment statistic is used only for ordering. The original specificity q values remain unchanged.

**Sensitivity analyses.** Each change is evaluated independently from the reconstructed baseline. Exact ranks and scores are in `ranks.csv`. Positive rank changes indicate a lower priority. `sensitivity.csv` reports top-list retention, rank correlation and median absolute shifts. `focus.csv` records requested candidates and flags missing ones. For datasets with miRNA expression data, the tables also give an mRNA-only comparison with the expression term removed. This helps distinguish the contribution of miRNA expression to the comparison.

## Specificity

These plots use the matched-target null CSV and degree-bin CSV under `5_robustness_validation/ranking/`, together with the run parameters. The module checks the empirical upper-tail P values against the stored permutation counts and verifies the BH adjustment using the recorded family size. Candidates without an integrated rank remain eligible for the specificity analysis. A top-N screen retains the full family denominator.

| Filename stem | Contents |
| --- | --- |
| `gene_score_by_degree` | Mean program score and percentage of genes with nonzero scores by target-degree bin |
| `null_z_distributions` | Uniform and matched z distributions with a standard normal reference |
| `matched_vs_uniform_z` | Paired z statistics with target count and specificity annotations |
| `integrated_rank_vs_specificity` | Priority rank and matched z for miRNAs with both values |
| `lowest_empirical_p_by_z` | The lowest empirical P values, displayed in z order and annotated with BH q values |
| `empirical_p_distribution` | Distribution of observed candidate P values |
| `bh_threshold` | Ordered P values and the BH boundary, saved as a separate plot |
| `relative_scored_genes` | Counts of nonzero-scoring genes relative to the first degree bin within each study |

Distribution plots describe the observed candidates. They do not establish control of type I error. The relative count comparison requires compatible degree-bin grids and a positive reference count. Plots requiring z statistics omit undefined values. The summary records the number of available pairs.

## Robustness

The module reads the run manifest, parameters, final R object, differential-expression results, ranked miRNAs and the tiered target cache. It verifies the cache SHA-256 against the original manifest. A TF tier audit is required if active TF promotion was used. A legacy analysis without a saved program-size table requires recoverable leading edges. The replay expects an unfiltered primary ranking and the standard tiered target cache.

Before computing any sensitivity fits, the module matches the original candidate membership, counts, score components, integrated priorities and ranks. A mismatch stops that diagnostic. The two exclusions are independent. One removes the most frequent top pathway among the leading 25 candidates, then rebuilds the activated gene tiers. The other removes interactions classified as unclassified from the measured and total target inventories. Both use the same scoring functions and saved settings as the original run. The analyses keep the original specificity q values.

Separate plots show priority versus target count, shortlist overlap, ranks by resource when available, and rank changes under each exclusion. The comparison of evidence sources uses the original resource-specific rankings. For that plot, keep `--run-resource-sensitivity=true` in the main analysis. See `tables/baseline_verification.csv`, `tables/sensitivity.csv` and `tables/alternative_scores.csv` for numerical checks. The exclusions never feed into the primary ranking.

## Software checks

Run `Rscript tests/run_all_tests.R` from the source directory. The tests include score reconstruction, input checks, the BH denominator, missing ranks, independent diagnostic definitions, and the default PNG resolution.