# How well do prediction intervals cover measured double responses?

**Keep ordinary ridge as the point forecast for now.** Allowing measurement uncertainty to vary by pair changed average absolute error by less than 0.001. The variable model narrowed 90% intervals by 1.8% and missed five more observations. The most informative finding for the presentation is that both methods missed about one in four measurements for pairs with fewer than 150 cells.

[Run All notebook](../../books/noise_score/noise_score_normanVariance.ipynb) · [Model and evaluation protocol](../model_notes/model_notes_varianceProtocol.md) · [Project decisions](../study_notes/study_notes_expansionDecisions.md)

## What changed

We forecast the observed log₂ RNA shift for four programs in each of 104 Norman development pairs. Each pair was held out once in the original five folds. Its two parent singles were available. Parents can recur across folds, so this tests new combinations of measured singles. The 27 previously evaluated v1 pairs stayed outside the experiment.

Both models add a ridge correction to the parent sum using three features per program and the same penalty of 0.1. The fixed model estimates one error variance per program and training fold. The variable model uses 300 cell resamples to estimate how much the parent and double measurements vary. It gives less weight to noisier training pairs, then combines propagated parent uncertainty, expected double measurement noise and remaining prediction error. Inner folds estimate the remaining variance. It can include errors in the mean model.

We planned for **250 cells per double**, close to the known development median of 253.5. The training data determined the relationship between cell count and double measurement variance. All 20 fitted intercepts reached the nonnegative lower bound of zero. Each held-out interval therefore uses the training slope divided by 250 for its double measurement component. The actual number of cells in a held-out double enters only the evaluation.

## Accuracy and uncertainty

Errors and widths use each program's root mean square single response as one unit. Lower errors and scores are better. Coverage should be close to the stated level. The interval score penalizes both wide intervals and misses, with a larger penalty for observations farther outside the interval.

| Metric across 416 forecasts | Fixed | Variable | Variable minus fixed, paired 95% range |
|---|---:|---:|---:|
| Mean absolute error | 0.4526 | 0.4519 | −0.0007 [−0.0094, +0.0078] |
| Root mean squared error | 0.6267 | 0.6300 | +0.0033 |
| Gaussian negative log score | 0.9129 | 0.9008 | −0.0121 [−0.0294, +0.0042] |
| Mean 90% interval width | 2.0132 | 1.9764 | −0.0369 [−0.0483, −0.0241] |
| 90% interval score | 2.7985 | 2.7958 | −0.0027 [−0.0570, +0.0507] |
| 90% coverage | 374/416 (89.9%) | 369/416 (88.7%) | −1.20 percentage points [−2.64, +0.24] |

The variable model lowered average absolute error on 49 pairs and raised it on 55. The largest program change was erythroid output (0.3709 to 0.3677). G1/S changed from 0.5947 to 0.5950, MHC-I from 0.5013 to 0.5015 and glycolytic enzymes from 0.34346 to 0.34342. For context, addition scored 0.5236 and the v1 repeatability blend scored 0.4532 on these same development pairs.

The ranges use 10,000 paired resamples of 104 pairs, keeping all four programs together and the fitted forecasts fixed. RMSE is a point comparison only. Shared parents, controls and overlapping training folds limit the independence of pairs. Removing each parent’s incident predictions in turn without refitting gave MAE differences from −0.0036 to +0.0013. The direction of the small accuracy difference depends on which parents are included.

[Accuracy and variance components](../../stats/noise_score/noise_score_accuracy.png) · [Editable SVG](../../stats/noise_score/noise_score_accuracy.svg) · [All scores](../../stats/noise_score/noise_score_summary.csv) · [Paired comparisons](../../stats/noise_score/noise_score_contrasts.csv) · [Parent sensitivity](../../stats/noise_score/noise_score_parentInfluence.csv) · [Point references](../../stats/noise_score/noise_score_pointBaselines.csv)

## Where calibration breaks down

At nominal 50%, 80%, 90% and 95%, fixed intervals covered 59.6%, 82.5%, 89.9% and 93.5%. Variable intervals covered 58.7%, 81.5%, 88.7% and 92.3%. Both covered too many observations in the center and too few at the widest level. The pooled 90% result hides larger differences by observed cell count.

| Cells in the measured double | Pairs | Fixed 90% coverage | Variable 90% coverage |
|---|---:|---:|---:|
| Under 150 | 19 | 57/76 (75.0%) | 56/76 (73.7%) |
| 150–299 | 53 | 201/212 (94.8%) | 199/212 (93.9%) |
| At least 300 | 32 | 116/128 (90.6%) | 114/128 (89.1%) |

These are marginal intervals for individual measured responses. The four outcomes from one double share cells. Cell count may also reflect the perturbation itself. This breakdown alone cannot establish why low-count pairs were harder to predict.

Changing the **planned** count to 100 or 500 gave average widths of 2.422 and 1.797 and coverage of 93.0% and 86.5%, respectively. All three plans were scored on the same measurements spanning 46 to 1,005 cells. A prospective test would specify a sampling plan in advance and evaluate it on new data collected or subsampled under that plan.

[Calibration and cell counts](../../stats/noise_score/noise_score_calibration.png) · [Editable SVG](../../stats/noise_score/noise_score_calibration.svg) · [Planned counts](../../stats/noise_score/noise_score_plannedDepth.csv) · [Fold diagnostics](../../stats/noise_score/noise_score_folds.csv)

## One missed response

For **DUSP9 + SNAI1**, G1/S fell by 0.687 log₂ units relative to control. The fixed prediction was −0.084 with a 90% interval of [−0.320, +0.152]. The variable prediction was −0.075 [−0.303, +0.154]. Both missed that fall and covered the erythroid rise of +1.375. We selected this example after seeing its large error in the earlier analysis. The intervals describe measured RNA shifts. They do not establish an inhibitory mechanism.

[Labeled example](../../stats/noise_score/noise_score_example.png) · [Editable SVG](../../stats/noise_score/noise_score_example.svg) · [Individual forecasts and bounds in log₂ units](../../stats/noise_score/noise_score_scores.csv) · [Biological interpretation](../panel_notes/panel_notes_biologicalScope.md)

## Reproduction and checks

The CPU notebook includes the cell extract, frozen tables and source. Run All rebuilds the resamples, both fits, tables and figures offline. A clean local execution reproduced all 19 files in the two result folders byte for byte. From the repository root, use the following commands for the original count source. The middle command is optional if the archived measurement file is present.

```sh
python -m pip install -e '.[cohorts]'
cpup-variance-measurements
cpup-variance-model
```

Rescoring 80,400 cells reproduced the frozen 420 single and 416 double responses within 5 × 10⁻¹⁵ log₂ units. The fixed predictions matched the archived ridge within 7 × 10⁻¹⁵. An independent ridge implementation reproduced the 20 fold-by-program fits. Changing held-out outcomes, resamples and realized cell counts left each fold's predictions, widths and training weights unchanged.

[Measurement manifest](../../stats/noise_input/noise_input_manifest.json) · [Model manifest](../../stats/noise_score/noise_score_manifest.json) · [Isolation checks](../../tests/model_tests/model_tests_varianceModel.py) · [Training weights](../../stats/noise_score/noise_score_trainingWeights.csv) · [Variance components per prediction](../../stats/noise_score/noise_score_predictions.csv)
