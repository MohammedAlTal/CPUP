# Did the repeatability penalty improve held-out predictions?

Across 27 previously held-out double activations, the repeatability penalty lowered the ensemble’s mean standardized absolute error from **0.5943 to 0.5904**. It helped 16 pairs and hurt 11. The mean gain of **0.00394** was small and its descriptive paired-bootstrap interval ranged from **−0.00239 to +0.01000**. Unblended ridge had the lowest test error at **0.5853**. The experiment supports learning a correction to addition in this screen. It gives limited evidence that penalizing instability adds predictive value beyond that correction. [Test figure](../../stats/model_tests/model_tests_figuresModelErrors.svg) · [Per-pair gains](../../stats/model_tests/model_tests_figuresPairGains.svg) · [All paired comparisons](../../stats/model_tests/model_tests_pairedComparisons.csv)

## Eight models on identical pairs

Each entry is the mean absolute miss scaled by the size of the program’s single-activation responses. The average gives each of the four programs equal weight within each pair, then gives each pair equal weight. The development column uses outer held-out predictions with blend weights learned inside each outer training set. The test column uses the single frozen fit on all 104 development pairs. Lower values indicate more accurate predictions.

| Predictor | Development, 104 pairs | Test, 27 pairs |
| --- | ---: | ---: |
| Ridge correction | 0.4526 | 0.5853 |
| Program weights with repeatability penalty | 0.4532 | 0.5904 |
| Shared weight | 0.4522 | 0.5904 |
| Program weights without repeatability penalty | 0.4520 | 0.5943 |
| Calibrated addition | 0.4714 | 0.6127 |
| Equal blend | 0.4654 | 0.6152 |
| Addition | 0.5236 | 0.6871 |
| Zero shift | 1.1342 | 1.2420 |

The penalized ensemble had 14.1% lower mean error than addition. Its test error differed from the shared-weight blend by only 0.000065 in its favor. The penalty’s own contribution was a 0.66% reduction against the identical unpenalized ensemble. The direction of that comparison reversed between development and test. Removing all test pairs incident to one parent at a time gave a gain ranging from 0.00200 to 0.00545, with 23–26 pairs remaining. The bootstrap resamples pairs within this cohort; some pairs share a parent and all share one experimental system. [Native and standardized errors by program](../../stats/model_tests/model_tests_modelMetrics.csv) · [Individual parent deletions](../../stats/model_tests/model_tests_parentSensitivity.csv) · [Development metrics](../../stats/model_fixed/model_fixed_developmentModelMetrics.csv)

## What the penalty changed

The final shared correction weight was 0.872. A weight of zero predicts the parent sum and a weight of one uses the full ridge correction. In all four programs the penalty increased the weight on ridge. In this dataset the ridge forecast could be more stable across repeat samples of the parent cells than the parent sum itself.

| RNA program | Ordinary weight | Penalized weight | Test MAE, ordinary | Test MAE, penalized |
| --- | ---: | ---: | ---: | ---: |
| G1/S replication | 0.979 | 1.000 | 0.8360 | 0.8360 |
| MHC-I assembly and loading | 0.808 | 0.927 | 0.6200 | 0.6054 |
| Glycolytic and lactate enzymes | 0.960 | 1.000 | 0.4153 | 0.4153 |
| Erythroid output | 0.678 | 0.709 | 0.5059 | 0.5047 |

MHC-I accounted for most of the held-out improvement attributable to the penalty. It also showed the largest decline in the final training objective’s mean squared discrepancy between half-sample forecasts, from 0.338 to 0.299 in squared standardized units. Both effects are descriptive. Cell halves measure sampling variability within one screen. [Weights and split-half discrepancies](../../stats/model_fixed/model_fixed_weights.csv)

## What was tested

The amendment was recorded after the first development ridge comparison. The eight model specifications, fitted parameters and 864 individual test forecasts were frozen before deriving any test shifts. The 108 measured shifts summarize 5,916 double-activation cells against 2,425 disjoint T-control cells in eight lanes. Those labels were opened in one batch and used for every comparison. This is evidence about these four RNA readouts for new combinations of known singles in the Norman K562 screen. Further choices motivated by these test outcomes would require fresh validation data. [Amendment](score_notes_v1Amendment.md) · [Scored forecasts](../../stats/model_tests/model_tests_predictionsAndOutcomes.csv) · [Measurement archive](../../stats/tests_shift/tests_shift_manifest.json) · [Reproduction and checksums](../usage_notes/usage_notes_v1Release.md)

[Program relationships](score_notes_v1Relationships.md) · [Project map](../README.md)
