# How does the correction rank on published Norman tasks?

**A gene-wise adaptation of our ridge correction had the lowest mean profile error in a replay of the nine-method Ahlmann-Eltze benchmark.** The advantage is largely explained by calibrating the magnitude of the additive response. Its ability to retrieve individual departures from addition was limited. These are retrospective results on a familiar screen.

## Why the two scores must stay separate

| Evaluation | Scored observations | Endpoint and metric | Addition | Ridge |
|---|---|---|---:|---:|
| [Original CPUP v1](score_notes_v1Test.md) | 27 frozen Norman pairs | Four RNA programs, mean standardized absolute error | 0.6871 | 0.5853 |
| [Ahlmann-Eltze et al., Fig. 1a](https://doi.org/10.1038/s41592-025-02772-6) | 62 pairs × 5 splits | 1,000 genes, mean Euclidean distance | 2.7658 | 2.3923 |

Both scores favor lower values. Only within-row comparisons are meaningful. The first row uses a familiar baseline on our own task. The second uses the paper's released data, split labels, readout genes, scoring code definitions and comparison methods. The new entry applies the same correction independently to each of 1,000 genes. The four-program predictor, graph estimator, ensemble penalty and frozen scGPT readout do not receive a published rank from this exercise.

This is a matched comparison to the roster in one paper. Newer methods have not been comprehensively tested here. The 310 scored rows contain 122 unique pairs. By unordered target names, 96 appeared in the previous CPUP development list and 26 in the earlier CPUP test list. We used only target names to check that overlap. No v1 labels, weights or forecasts were used in fitting. Each benchmark split trained from scratch. Familiarity with Norman still limits the independence of the evidence.

## Reconstructing the benchmark

We used the [authors’ final Zenodo archive](https://doi.org/10.5281/zenodo.16092690), the [published analysis code](https://github.com/const-ae/linear_perturbation_prediction-Paper/blob/main/notebooks/double_perturbation_analysis.Rmd), [Figure 1 source data](https://pmc-oa-opendata.s3.amazonaws.com/PMC12328236.1/41592_2025_2772_MOESM3_ESM.xlsx) and [Extended Data Figure 2 source data](https://pmc-oa-opendata.s3.amazonaws.com/PMC12328236.1/41592_2025_2772_MOESM6_ESM.xlsx).

1. Verify all four input checksums. Read the 19,264-gene vectors from the original R objects. Select the 1,000 genes highest in the control profile, preserving the original order for ties. All five copies of the observed expression profiles match exactly after alignment.
2. Use one control, 100 measured singles and 62 training doubles per split. As in the published analysis, pool its 31 `test` and 31 `val` doubles for evaluation. CPUP never uses either group for tuning. Models receive the measured single responses of both parents.
3. Subtract the control mean from each parent profile. Per gene, use the parent sum, absolute difference and product to predict the difference between the training double response and the parent sum. Reuse [our v1 ridge code](../../codes/model_ridge/model_ridge_fitRidgeFold.py) with train-only feature centering and scaling, free intercept and fixed penalty 0.1. The single-response scaling factor cancels after standardizing each feature and converting forecasts back to the native expression units. No test genes or pairs were selected for high performance.
4. Compute the Euclidean distance between predicted and observed profiles per pair, then take the mean. For Pearson delta, subtract the control from both profiles, calculate the signed correlation across the same 1,000 genes for each pair and average. The no-change prediction has zero variance after centering, so its correlation is undefined.
5. Score all archived predictions directly. We reproduced all 2,790 pair-level source records, with maximum absolute differences below 6 × 10⁻¹⁴ for distance and 1.4 × 10⁻¹⁴ for Pearson delta. Source scores in both journal panels agree. We reused the authors’ stored predictions for comparison methods. We did not retrain the published deep models.

[Input audit](../../stats/bench_score/bench_score_archiveAudit.json) · [Original split labels](../../stats/bench_score/bench_score_splits.csv) · [Scored rows](../../stats/bench_score/bench_score_scores.csv) · [Rankings](../../stats/bench_score/bench_score_ranking.csv) · [Rankings per split](../../stats/bench_score/bench_score_splitRanking.csv)

## Profile prediction

| Distance rank | Method | Mean L2 ↓ | Mean Pearson delta ↑ |
|---:|---|---:|---:|
| 1 | CPUP gene-wise ridge | 2.39226 | 0.89239 |
| 2 | Additive | 2.76581 | 0.89178 |
| 3 | Geneformer | 3.47850 | 0.77283 |
| 4 | GEARS | 4.09565 | 0.63106 |
| 5 | scBERT | 4.27926 | 0.61006 |
| 6 | UCE | 4.27936 | 0.61012 |
| 7 | scGPT | 4.61595 | 0.52686 |
| 8 | scFoundation | 4.72158 | 0.53719 |
| 9 | No change | 5.61649 | Undefined |
| 10 | CPA | 12.20469 | 0.14608 |

These comparisons use the versions and adaptations in the [paper's Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12328236/). Geneformer, UCE and scBERT used linear decoders. The authors used observed expression of the perturbed genes as input to UCE and scBERT, an information advantage those two implementations may have had. Results do not describe every use of the named models.

The CPUP adaptation reduced mean L2 by **13.5%** relative to the published additive score, winning 236 of 310 scored rows and all five splits. The paired mean difference was −0.37355 with a descriptive 95% range of −0.50444 to −0.25761. Its Pearson delta was nominally first among nine defined values, yet the difference from addition was only +0.00061 with a range of −0.00477 to +0.00582. Ridge led on that metric in just two splits. Even using the 155 rows labeled `test` alone, mean L2 was 2.4396 versus 2.7949 for addition, and mean Pearson delta was 0.8910 versus 0.8917.

We resampled 122 unique pair identities 10,000 times with seed 4548, keeping all appearances together and retaining the paper's row weighting. Fits stayed fixed. Repeated training sets and shared parents induce dependence that this procedure cannot fully capture. These are descriptive ranges. Giving every unique pair equal weight instead gave an L2 difference of −0.3951.

## Does a simple correction explain the improvement?

**Yes, largely.** Three follow-up controls were added after the principal comparison and sit outside the published nine-method roster.

| Control | How fit on the 62 training pairs | L2 ↓ | Pearson delta ↑ |
|---|---|---:|---:|
| Global calibration | One least-squares slope for all additive shifts | 2.4883 | 0.89178 |
| Gene-wise calibration | One slope per gene, limited to 0 through 2 as in v1 | 2.4748 | 0.89280 |
| Sum-only ridge | One intercept and a regularized correction to the sum per gene | 2.4103 | 0.89368 |
| Full gene-wise ridge | Also include the absolute difference and product | 2.3923 | 0.89239 |

The sum-only fit accounted for **95.2%** of the reduction in distance from addition to full ridge. Adding two features reduced L2 by just 0.0181, with a paired range for full minus sum-only of −0.0500 to +0.0131. Sum-only ridge also had a slightly higher Pearson delta. Thus a good rank on profile distance provides little evidence that the additional features taught us a new biological interaction.

[Diagnostic controls](../../stats/bench_score/bench_score_diagnostics.csv) · [Paired comparisons](../../stats/bench_score/bench_score_contrasts.csv) · [Individual control scores](../../stats/bench_score/bench_score_diagnosticScores.csv)

## Retrieving interactions

The separate [Figure 1c task](https://doi.org/10.1038/s41592-025-02772-6) asks whether a predictor can identify individual gene responses that depart substantially from the additive expectation. An event here is one readout gene under one double perturbation. It does not establish direct regulation, a molecular interaction between the perturbation targets or a causal link between programs.

We recovered the [authors’ reported local false-discovery boundaries](https://github.com/const-ae/linear_perturbation_prediction-Paper/blob/main/notebooks/double_perturbation_analysis.html) by locating the unique full-precision observed residuals that round to −0.2138857 and +0.2017037. These cutoffs reproduce the published 5,035 positive labels among 124,000 responses. We reused the source's thresholds, without refitting its empirical null. The full-screen labels are for evaluation only.

For each held-out split, we ranked the absolute predicted departures from the archive's additive profile. We reproduced its original single-precision addition in the same order. The ranked list gives a recall curve against the false discovery proportion (FDP), the fraction of flagged events that are false positives. We used the paper's cumulative maximum, interpolation and averaging across five splits. All 808 published curve coordinates matched to within 5 × 10⁻¹⁵. Addition has identically zero predicted deviations and the paper excludes it from this ranking. No-change can nevertheless rank events because its distance from addition is larger when parent responses are large.

| FDP | CPUP recall | No-change recall | CPUP rank among nine |
|---:|---:|---:|---:|
| 10% | 1.40% | 0.66% | 1 |
| 20% | 5.62% | 3.71% | 1 |
| 50% | 21.80% | 27.20% | 2 |

These operating points were selected for explanation after inspecting the full curve. At 10% FDP we recover roughly one in 71 positive events. The relative rank looks encouraging at low FDP, yet the absolute recall is low and the ordering changes at other thresholds. The curves are retrospective summaries using the observed labels. They do not calibrate an operational threshold for a new experiment.

[Interaction curves and ranks at all 101 coordinates](../../stats/bench_score/bench_score_interactionCurves.csv) · [Curve audit](../../stats/bench_score/bench_score_interactionAudit.json)

## Reproduce locally

From the project root, the compact replay runs on CPU with the project's NumPy and pandas dependencies.

```sh
PYTHONPATH=src python -m cdse_panel.benchmark_cli
PYTHONPATH=src python -m cdse_panel.benchmark_interactions
```

The first command refits the new predictor, recomputes diagnostic controls and ranks it against the archived source scores. The second refits the same predictor and compares its curve with the paper's source curves. Both commands check the compact input hashes. To validate against all archived predictions, append `--from-archive` to each command. That route requires Rscript, curl and openpyxl. It downloads around 1.65 GB once into a local cache and verifies the source checksums before reading the R files. Use `--cache` for another location and `--output-dir` for separate replay outputs.

The compact input files contain an extract of Constantin Ahlmann-Eltze's [Zenodo archive](https://doi.org/10.5281/zenodo.16092690), distributed under the [MIT notice](../../stats/bench_score/bench_score_lICENSE.md). The two published CSV files contain selected columns from the original data of Ahlmann-Eltze, Huber and Anders, *Nature Methods* (2025), [DOI 10.1038/s41592-025-02772-6](https://doi.org/10.1038/s41592-025-02772-6), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We renamed the correlation column and converted spreadsheet tables to CSV. CPUP predictions, resampling, control comparisons and ranks are our calculations.

[Tests](../../tests/model_tests/model_tests_publishedBenchmark.py) · [Project map](../README.md)
