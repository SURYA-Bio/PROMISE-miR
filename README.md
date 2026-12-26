# PROMISE-miR v2.0.1

[![DOI](https://zenodo.org/badge/github/1511948599.svg)](https://doi.org/10.5281/zenodo.25644176)

PROMISE-miR ranks human miRNAs by how much of a transcriptional program they are predicted to repress. You compare two groups of RNA-seq samples: a reference state (group A) and the state you want to move cells out of (group B). The pipeline finds the gene programs enriched in group B. It then ranks miRNAs by how many of those program genes their validated and predicted targets cover, weighted by target evidence. The top of the ranking is a shortlist of miRNA mimics to test.

We developed and applied it to therapeutic resistance: parental versus drug-resistant cancer cells. The same workflow applies to other two-state comparisons in cancer, such as tumour versus normal or primary versus metastatic, by changing the group labels. We have not evaluated those settings. The score is a hypothesis-generating index; it does not by itself show target engagement, reversal of the resistant state or a therapeutic effect.

## Quick start

**1. Install R 4.4.2 and Bioconductor 3.20**, then restore the package versions used for the published runs. Run this from the code folder:

```r
install.packages("renv")
library_dir <- file.path(getwd(), "release-library")
dir.create(library_dir, showWarnings = FALSE)
renv::restore(project = getwd(), library = library_dir, prompt = FALSE)
```

**2. Check the installation.** This needs no project folder, no data and no databases, and takes about a minute:

```bash
Rscript tests/run_all_tests.R
```

Expect `9 of 9 test files passed`. If a file fails on a missing package, install it and run again; the package list is under [Tests and verification](#tests-and-verification).

**3. Create a project folder** using the layout under [Inputs](#inputs). The code folder and the project folder are separate — the pipeline never writes into its own folder.

**4. Put your two required files in `data/`**: a gene-by-sample count matrix and a sample table. [Inputs](#inputs) shows exactly what both look like.

**5. Download the miRNA-target resources into `databases/`.** miRTarBase is required, miRDB is strongly recommended. Both are free but need registration.

**6. Run it**, naming the project folder and the two group labels exactly as they appear in your metadata:

```bash
Rscript run_PROMISE_miR.R --project-dir /path/to/My_PROMISE_Project \
  --group-a parental --group-b resistant
```

Then open `results/README_results_guide.md`, then `results/1_key_results/`.

There is no bundled example dataset, because the target databases are licensed separately and cannot be redistributed here. Step 2 is the installation check that an example dataset would otherwise provide.

## What you get

Two pieces of information for every miRNA:

1. **Coverage rank** (`rank`, `integrated_priority_score`). This shows how strongly the miRNA's targets cover the programs enriched in group B, combined with the miRNA's own loss in group B when miRNA-seq is available. It is the main ranking. Because it sums over targets, miRNAs with many targets tend to rank high.
2. **Targeting specificity**, from the degree-matched null (`specificity_z`, `specificity_p`, `specificity_q`, `is_program_specific`). This shows whether the miRNA's targets fall in the program more often than random genes that are targeted by a similar number of miRNAs — whether its targeting is specific to the program rather than typical of any miRNA. It annotates the ranking and does not filter it.

**Two different FDRs.** The specificity FDR above is the BH-adjusted P of a gene-label permutation test. It is not the miRNA differential-expression FDR (`mirna_padj`), which asks whether the miRNA's own abundance differs between the groups. The two ask different questions and usually give very different numbers: in our colorectal data 452 of 999 measured miRNAs are differentially expressed at FDR 0.10, while 3 of 2,689 pass the specificity test. To keep them apart, nothing about the specificity test is called an FDR anywhere in the output: it is `specificity_q` (and "q" on figures), while `mirna_padj` is the miRNA FDR. Say which one you mean in the text as well.

A miRNA high in both columns covers the program and does so specifically. A miRNA with a high rank but no null support covers the program broadly but no more than a typical miRNA would. Report both columns.

## Requirements

- R 4.4.2 and Bioconductor 3.20 (the versions used for the published runs; `renv.lock` lists every package version).
- Human data only. The target resources are human (hsa) records.
- At least two samples per group; three or more is strongly preferred, and the published runs use three. Optional modules with higher thresholds are skipped automatically and do not affect the ranking: exploratory pathway-level machine learning needs 6 samples in total and 2 per group, and nested leave-one-out cross-validation needs 12 in total.
- Run time is about 25 minutes per dataset on a laptop, of which the matched null takes 8–10 minutes.

To install the exact package versions into a separate library:

```r
install.packages("renv")
library_dir <- file.path(getwd(), "release-library")
dir.create(library_dir, showWarnings = FALSE)
renv::restore(project = getwd(), library = library_dir, prompt = FALSE)
```

## Inputs

```
My_PROMISE_Project/
  data/
    count_matrix.csv                           required
    sample_metadata.csv                        required
    mirna_count_matrix.csv                     optional (matched miRNA-seq)
    mirna_sample_metadata.csv                  optional
  databases/
    mirna/
      hsa_MTI.csv                              required     (miRTarBase)
      mature.fa                                optional     (miRBase)
      mirdb/
        miRDB_v6.0_prediction_result.txt.gz    recommended  (miRDB)
    depmap/
      CRISPRGeneEffect.csv                     optional
      Model.csv                                optional
      CRISPRInferredCommonEssentials.csv       optional
  results/                                     created by the run
```

This is the layout the default file names expect: `--mirtarbase-file` defaults to `mirna/hsa_MTI.csv`, so the miRTarBase file must sit in `databases/mirna/`. If you would rather keep `databases/` flat, pass the bare name instead (`--mirtarbase-file hsa_MTI.csv`). A bare name is searched for in `databases/`, `databases/mirna/`, `databases/mirna/mirdb/` and `databases/depmap/`, so it works with either layout.

### What the two required files look like

`data/count_matrix.csv` — the gene identifier in the first column, then one column of raw counts per sample:

```
gene,PAR_1,PAR_2,PAR_3,RES_1,RES_2,RES_3
TP53,1842,1766,1903,1211,1174,1298
CDKN1A,933,1012,897,2451,2388,2502
ABCB1,12,9,15,874,912,803
```

`data/sample_metadata.csv` — one row per sample:

```
sample,group
PAR_1,parental
PAR_2,parental
PAR_3,parental
RES_1,resistant
RES_2,resistant
RES_3,resistant
```

**The values in `sample` must match the count-matrix column names exactly, including case.** If they cannot — for example when the matrix uses GEO accessions — add a `count_matrix_column_name` column to the metadata giving the matching column for each sample.

- `count_matrix.csv`: the first column is the gene identifier; tell the pipeline which kind it is with `--gene-id-type` (`SYMBOL`, `ENSEMBL` or `ENTREZ`). Use raw integer counts with `--data-type counts` (DESeq2), or processed values with `--data-type normalized` (limma).
- `sample_metadata.csv`: `sample` and `group` are required. Optional columns are `include` (set to `FALSE` to drop a sample without deleting the row), `batch`, `cell_line`, `patient_id` and `count_matrix_column_name`. `batch`, `cell_line` and `patient_id` can be used as model covariates.
- The miRNA files, when present, follow the same layout, with the mature miRNA name in the first column.
- Downloads:
  - miRTarBase: https://mirtarbase.cuhk.edu.cn/ (human MTI file).
  - miRDB: https://mirdb.org/download.html.
  - miRBase `mature.fa`: https://www.mirbase.org/download/.
  - DepMap: https://depmap.org/portal/data_page/.
  - MSigDB collections are fetched by `msigdbr`.

  The merged target table is built in `databases/` on the first run and reused afterwards.
- `tools/prepare_GSE119603.R` rebuilds the colorectal (CRC) inputs from the GEO deposit.

## Run

Edit the START HERE block at the top of `run_PROMISE_miR.R` (project folder, group labels) and run it:

```bash
Rscript run_PROMISE_miR.R
```

Or give the options on the command line, or read them from a file:

```bash
Rscript run_PROMISE_miR.R --project-dir /path/to/project --group-a parental --group-b resistant
Rscript run_PROMISE_miR.R --args-file config/CRC_New.args       # settings of the CRC run
Rscript run_PROMISE_miR.R --help                                # every option
```

Command-line options override both the START HERE block and an args file. In RStudio, open `run_PROMISE_miR.R` and click **Source**. Keep `run_PROMISE_miR.R` next to the `R/` folder.

**Rerunning into the same project.** If `results/` already holds files, it is renamed to `results_previous_<date_time>` before the run starts, so two runs never mix in one folder. Nothing is deleted. Use `--existing-results stop` to refuse instead, or `--existing-results overwrite` for the old behaviour.

## Settings you may want

| Option | Default | What it does |
|---|---|---|
| `--group-a`, `--group-b` | parental, resistant | Group labels exactly as in the metadata. Positive fold change means higher in group B. |
| `--objective` | reverse_B | The only option so far: rank mimics that repress programs enriched in group B. To reverse group A, swap the labels. |
| `--use-mirna-data` | auto | Use matched miRNA-seq if present (`on` to require it, `off` to ignore it). |
| `--specificity-q-cutoff` | 0.10 | Targeting-specificity cutoff: the `specificity_q` at or below which a miRNA is called program-specific. |
| `--primary-requires-specificity` | FALSE | TRUE keeps only program-specific miRNAs in the main ranking. It also skips the robustness and S9 comparison diagnostics, which replay the unfiltered ranking. |
| `--target-null-degree-bins` | 20 | Degree bins for the null. 1 gives the uniform null of v1.3. Use 10 or 50 as a sensitivity check. |
| `--target-null-permutations` | 499999 | Permutations for the null. 49999 is fine for a quick look. |
| `--null-plot-top-n` | 30 | miRNAs in the null figure and in `top_miRNAs_by_degree_matched_null.csv`. |
| `--target-weight-binding` | 0.60 | Confidence weight of CLIP/CLASH binding evidence. Rerun at 0.45 and 0.75 as a sensitivity check. |
| `--promote-active-tf-tier` | TRUE | Inferred active TFs get the top gene tier (1.25). FALSE is the sensitivity analysis. |
| `--run-baseline-rankings` | follows the benchmark | TRUE adds simple same-data baselines (miRNA logFC, hypergeometric target enrichment). |
| `--tier-a-target-evidence` | reporter | Target evidence Tier A requires (see below): `reporter`, `site_specific` or `none`. |
| `--program-relevance-filter` | cancer | Which enriched pathways may be scored. `off` scores every significant pathway — use it for non-cancer comparisons. |
| `--cancer-pathway-prefixes` | 42 prefixes | Name prefixes that mark a set as cancer-relevant whatever `--cancer-pathway-keywords` says (see the note below). |
| `--stemness-pathway-pattern` | `(^\|_)STEM(NESS)?(_\|$)` | Regex marking stemness sets as relevant. Token-bounded so `STEM` does not match `SYSTEM`. |
| `--include-c6` | TRUE | Include MSigDB C6 oncogenic signatures. They are tested **and scored**, not only annotated. |
| `--weight-regulator` | 0.00 | Weight of the TF-targeting axis. Off by default; above 0 it counts active TFs twice (see below). |
| `--weight-promiscuity-penalty` | 0.00 | Weight of the promiscuity penalty. Off by default. |

**How the pathway filter composes.** `--cancer-pathway-keywords` only *adds* to `--cancer-pathway-prefixes`: a set whose name starts with any listed prefix is kept whatever the keyword list says, and the default prefixes include `HALLMARK_`, so every Hallmark set matches. Narrowing the keyword list therefore does not narrow the result. For a comparison that is not about cancer, either set `--program-relevance-filter off` (scores every significant pathway) or pass an empty `--cancer-pathway-prefixes` to score on your own keywords alone.

**Two components are off by default.** `--weight-regulator` and `--weight-promiscuity-penalty` are both `0.00`, so the production score has five active components: program opposition (0.75), coherence (0.20, split evenly between program depth and breadth), the validated-target bonus (0.05), the protective penalty (−0.20) and the miRNA expression-loss axis (0.25 when matched miRNA-seq is used). Both inactive axes are still computed and reported as diagnostics. Raising `--weight-regulator` above 0 reinstates a double count: inferred active TFs are already promoted into the top gene tier, so they would contribute on the program axis and again on the regulator axis.

**The score is a within-run rank.** Each component is converted to a rank between 0 and 1 across the scored miRNAs, and the weighted sum is itself re-ranked before the expression axis is mixed in. Two consequences: `integrated_priority_score` has no absolute meaning and is not comparable between datasets, or between runs whose eligibility differs; and because the composite is re-ranked, the weights matter only through their ratios, not their magnitudes.

## Results

Open `results/README_results_guide.md` first. It lists every file this run wrote, with a one-line description. Start with `1_key_results/`:

| File | Contents |
|---|---|
| `ranked_miRNA_program_opposition.csv` | Main ranking: every scored miRNA, with the null columns |
| `top_miRNAs_by_degree_matched_null.csv` | The miRNAs with the strongest null support (all passing, then the next best up to 30) and their coverage rank |
| `top_miRNA_candidate_quick_review.csv` | Top candidates with the columns needed to judge them |
| `ranked_miRNA_seed_family_collapsed.csv` | One row per seed family |
| `miRNA_reversal_run_summary.csv` | One-page run summary |
| `PROMISE_miR_key_results.xlsx` | The key tables in one workbook |

GSEA is run separately within each collection (Hallmark, KEGG_LEGACY, Reactome, C6), so each FDR is controlled within its own collection and not jointly across the four. C6's many correlated signatures would otherwise inflate the null for the curated collections.

Other folders: `2_expression_signature/` (DE), `3_pathway_programs/` (GSEA and programs), `4_mirna_scoring/` (inputs, all miRNAs, top-candidate details), `5_robustness_validation/` (null model, weight and database sensitivity), `6_figures/` and `7_run_record/` (log, parameters, package versions, input checksums).

## Candidate evidence tiers

Each miRNA also gets a descriptive tier (`evidence_tier_short`), which does not change its rank:

| Tier | Meaning |
|---|---|
| A | Significantly and strongly lost in group B (FDR ≤ 0.10, log2FC ≤ −0.5), present in group A, and at least one target in a program enriched in B that is validated by a reporter assay (or by curated site-specific evidence) |
| B | Lost or trending down in group B, but not Tier A |
| C | Measured in the miRNA data, not lost |
| D | Not measured (no matched miRNA-seq) |

Reporter evidence comes from miRTarBase, which does not record whether an assay included a binding-site mutant. Site-mutant evidence is the stronger proof of a direct target. To use it, supply a curated table of miRNA–target pairs with `is_site_specific = TRUE`, `site_evidence_reference` and `site_evidence_description`, and set `--tier-a-target-evidence site_specific`. Building such a table for the candidates being validated is a planned extension.

## The matched null in brief

For each miRNA, the observed statistic is the sum over its targets of the target's confidence weight multiplied by the target gene's program score. Gene labels are then permuted 499,999 times, only among genes in the same bin of target degree (20 equal-size bins of how many miRNAs target each gene). The same permutations are used for every miRNA. P values are one-sided, and FDR is Benjamini–Hochberg over all miRNAs with at least 5 targets in the background.

**The null tests a different statistic from the one that sets the rank.** The statistic above is the program-opposition sum plus a program-count term. The published rank comes from `integrated_priority_score`, which additionally carries program depth, the validated bonus, the protective penalty and miRNA loss, and which rank-normalises every component. The permutation test is therefore a test of program-targeting specificity for an interpretable linear statistic, not a test of the composite ranking statistic; report it as the former. A rank-based composite cannot be permuted this way, which is why the linear surrogate is used.

Matching on degree matters. Program genes are often more (or less) heavily targeted than other genes, and a uniform null then makes every miRNA look enriched (or depleted). In our colorectal data the median miRNA z was +0.68 under a uniform null and −0.05 with degree matching. `5_robustness_validation/ranking/miRNA_matched_null_resolution.csv` reports this calibration check for every run.

## Tests and verification

```bash
Rscript tests/run_all_tests.R                 # 9 test files, about 1 min
Rscript tools/compare_runs.R results_previous_<date_time> results   # compare two runs file by file
Rscript tools/check_matched_null.R --results <results> --targets <target cache> --bins 20
```

The last command recomputes the matched null from a finished run's tables. Use it to compare binning choices without rerunning the pipeline.

The tests need no Bioconductor packages, only these from CRAN: `dplyr`, `tibble`, `tidyr`, `stringr`, `vctrs`, `Matrix`, `data.table`, `readr`, `janitor`, `pROC`, `openxlsx`, `openssl`, `ragg`, `ggplot2`, `ggrepel`. A missing one can surface as an unrelated assertion failure, so install them before reading a failure as a real one.

These are unit tests of the helpers, the evidence classifier, the degree-matched null, the ranking diagnostics and the output registry. There is no end-to-end integration test: the DE, enrichment, TF-activity and figure modules are covered only by running the pipeline on real data.

## If a run stops

| What you see | What it means |
|---|---|
| `GROUP_A and GROUP_B must both exist in metadata group column` — the message lists the groups it did find | `--group-a` / `--group-b` do not match the `group` values in your metadata. Matching is case-sensitive. |
| `Metadata must contain sample column` or `Metadata must contain group column` | The metadata header is missing one of the two required column names. |
| `Expression matrix should have one gene column and at least two sample columns` | The count matrix was read as one column, usually because a semicolon- or tab-separated file was saved with a `.csv` extension. |
| A missing-package error from `library()` or `requireNamespace()` | Restore the lockfile (Quick start step 1). The pipeline also tries to install missing packages itself; `--install-missing-packages FALSE` turns that off. |
| Very few genes survive, or almost nothing is significant | Check that `--gene-id-type` matches your first column. A mismatch loses most genes when the target database is joined. `7_run_record/` records the identifier QC for the run. |
| The miRTarBase file is reported as missing at startup | See the folder-layout note under [Inputs](#inputs). |
| An empty primary ranking, with the run otherwise completing normally | A valid result, not a failure: no miRNA passed the eligibility rules. The run log and `miRNA_reversal_run_summary.csv` record which filter removed them. |

## Code layout

| File | What it does |
|---|---|
| `run_PROMISE_miR.R` | START HERE settings and the ordered list of modules |
| `R/00_paths_and_outputs.R` | Input paths and the output registry (every file the pipeline writes) |
| `R/01_settings.R` | Every setting: flag, default, help |
| `R/02_setup.R` | Argument parsing, `--args-file`, results-folder handling, run log, input checks |
| `R/03_helpers.R` | Shared helpers |
| `R/04_benchmark_inputs.R`, `R/05_target_evidence.R` | Reference data and assay-level target evidence |
| `R/06_scoring_core.R`, `R/07_ranking_helpers.R` | Shared scoring, tier functions and ranking diagnostics |
| `R/10_target_database.R` | Combined miRTarBase and miRDB target table |
| `R/20`–`28` | Expression signature, quality control, enrichment, stability and figures |
| `R/30`–`37` | Ranking, matched null, validation, annotation, figures and final outputs |
| `R/40_diagnostics.R` | Loads the enabled analyses after ranking and records files and checksums |
| `R/41`–`43` | Specificity inputs, figures and outputs |
| `R/50`–`54` | Robustness inputs, refits, sensitivity analysis, figures and outputs |
| `R/60`–`63` | Method-comparison inputs, alternative rankings, component ablations and S9 plots (one study per run) |
| `tools/run_diagnostics.R` | Runs the same diagnostics on completed projects |
| `config/` | Settings of the CRC and PDAC runs (`--args-file`) |
| `tests/`, `tools/` | Tests and command-line utilities |

## Checking a weighting choice you may disagree with

Genes are scored in tiers: a leading-edge gene of an enriched pathway counts 1.00, another member of that pathway 0.50, and a gene that is up-regulated but outside every enriched pathway only 0.15. In our colorectal data that puts 94% of the score on genes with pathway membership, while the 2,709 up-regulated genes outside every enriched pathway (70% of the scored genes) carry 5%.

Whether pathway membership deserves that much weight is a judgement, and pathway annotation has its own bias toward well-studied genes. The weights are settings, so you can test it:

```
Rscript run_PROMISE_miR.R --args-file config/CRC_New.args \
  --gene-tier-leading-edge 1 --gene-tier-pathway-member 1 --gene-tier-deg-only 1 \
  --results-dir <a new folder>
```

With the tiers flattened, the specificity test asks only whether a miRNA targets the genes that went up in group B, with no pathway layer. If the same candidates come out, the result does not depend on the pathway weighting and you can say so. If different ones appear, the weighting is driving the candidates and that belongs in the methods rather than in the defaults.

## Limitations

- Human only.
- The gene tiers, TF activity and pathway programs all come from the same differential expression, so they are not independent evidence.
- Pathway relevance uses a cancer keyword filter by default (`--program-relevance-filter`).
- Target databases favour well-studied miRNAs; the coverage rank inherits this.
- DepMap dependency is basal viability, not a state-specific dependency.
- Tier A uses reporter-assay evidence by default. Site-mutant confirmation needs a curated table (see Candidate evidence tiers).
- The coverage rank correlates strongly with the number of targets a miRNA has. The S9 comparison quantifies this against a target-count ranking on the same data; read it before interpreting any individual rank.
- The specificity test uses a linear surrogate for the ranking statistic, not the ranking statistic itself (see The matched null in brief).
- Only two datasets have been run with this code, both parental versus drug-resistant cell models. The two-state design is general, but no non-resistance comparison has been evaluated.

## New in v2.0

After saving the primary ranking, PROMISE-miR compares it with two simple rankings and measures how ranks change when two scoring choices are varied individually. These diagnostics leave the production weights, eligibility rules, scores, rankings and matched null unchanged.

A standard run generates the individual S9 plots automatically for the study being analysed. The project's `results/6_figures/5_robustness/comparison/` folder contains the panels as separate 600 dpi PNGs with vector PDF copies. The comparison is always within one study: PROMISE-miR is placed next to a target-count ranking and a hypergeometric enrichment ranking of the same eligible miRNAs, and two scoring components are removed in turn. No other project is read. To regenerate just these panels from a completed project, run this command from the code folder and choose an unused output directory.

```sh
Rscript tools/run_diagnostics.R S9_run PDAC=/path/to/PDAC --mode=comparison
```

Look under `S9_run/comparison/figures/` and `S9_run/comparison/tables/`. The [diagnostics guide](DIAGNOSTICS.md) explains each panel, study selection, sensitivity analyses and interpretation.

## Version history

| Version | Change |
|---|---|
| 1.4.1 | The figure typography used in this release. |
| 1.5.0 | Independent specificity plots and verified sensitivity analyses. |
| 1.5.1 | Within-study method comparisons and two further sensitivity analyses (S9). |
| 2.0.0 | The S9 comparison and robustness diagnostics run as part of a standard run. |
| 2.0.1 | Packaging and documentation only: licence and citation added, the test suite runs from a clean checkout, example paths are placeholders, and the cancer name prefixes and stemness pattern became settings (`--cancer-pathway-prefixes`, `--stemness-pathway-pattern`) with their previous values as defaults. No scoring, ranking, null or eligibility behaviour changed; a default run reproduces v2.0.0 exactly. |

See [DIAGNOSTICS.md](DIAGNOSTICS.md) for the diagnostics added in 1.5.0 onward.

## Citation and licence

The code is released under the MIT Licence (see [LICENSE](LICENSE)). Machine-readable citation metadata is in [CITATION.cff](CITATION.cff); the accompanying publication will be added there on acceptance.

The licence covers this source code only. miRTarBase, miRDB, miRBase, MSigDB, DoRothEA and DepMap carry their own terms and are not redistributed here. Check each one before redistributing any file derived from it, including the merged target cache.
