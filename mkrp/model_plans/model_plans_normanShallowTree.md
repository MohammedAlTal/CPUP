# Can a shallow tree recover the RNA shifts that calibration misses?

[Measured program links recovered by each forecast](../../stats/assay_split/assay_split_networksFiguresShallowTree.png) · [Network definitions and full edge tables](model_plans_normanProgramNetworks.md)

**Keep the calibrated sum for overall prediction.** On 104 Norman K562 development pairs, adding a shallow tree raised mean absolute error from **0.5403 to 0.5524**. The tree recovered seven more large departures across the 32 primary programs. Its advantage largely disappeared when both models could flag the same number of responses. [Labeled figure](../../stats/model_trees/model_trees_figuresNonlinearComparison.png) · [CPU Run All notebook](../../books/input_terms/input_terms_normanNonlinear.ipynb)

![Held-out error by fold and recovery of large upward and downward departures from addition](../../stats/model_trees/model_trees_figuresNonlinearComparison.png)

*A shows the shallow tree’s MAE minus the calibrated sum’s MAE on the five held-out folds. The diamond combines 104 pairs and its interval is a 95% whole-pair bootstrap. Overall MAE was 0.5524 for the tree and 0.5403 for the calibrated sum. B gives recall among 187 observed above-addition and 170 below-addition events. C gives the fraction of each model’s calls that matched the measured direction and cleared the same threshold.*

## What the model learned

For each program, start with the forecast from the calibrated sum of the two single-activation responses. Then let a small regression tree adjust that forecast according to the sum or the absolute gap between the parent shifts. Each terminal group must contain at least 12 training pairs. The tree adds the mean remaining RNA error in that group. Swapping the two parents leaves the prediction unchanged.

We kept the same five outer folds as the preceding analysis. For each rotation, the four training folds supplied a second, internal comparison of depths one and two. **All five rotations chose depth one**, allowing one split per program. Each reported prediction came from a fit that never saw that pair's double outcome. We set the model specification before fitting it. Earlier analyses had already examined these development pairs. [Pre-fit specification](model_plans_shallowTreeProtocol.md) · [Depth decisions](../../stats/model_trees/model_trees_depthSelection.csv) · [Fitted splits](../../stats/model_trees/model_trees_outerTreeNodes.csv)

## Overall error

| Forecast | Primary MAE · 32 programs | Sensitivity MAE · 7 programs |
|---|---:|---:|
| Raw addition | 0.6222 | 0.7204 |
| Calibrated sum | **0.5403** | **0.6085** |
| Calibrated sum + tree | 0.5524 | 0.6300 |

Errors are in units of each program's typical single-target response. We averaged program errors within each pair and gave all 104 pairs equal weight. The tree improved **43 pairs** and worsened **61**. The increase in primary MAE was **0.0121** (paired 95% bootstrap interval **0.0036 to 0.0204**). The interval resamples whole pairs while holding the predictions fixed. Overlapping training folds and recurring parents limit inference to other experiments. [Overall scores](../../stats/model_trees/model_trees_overallErrors.csv) · [Paired contrasts](../../stats/model_trees/model_trees_pairedContrasts.csv)

## Which large departures did it recover?

An event is a measured double whose signed RNA shift falls unusually far above or below **raw addition** for that program. The cutoff is the 90th percentile of absolute departures among that outer fold's training pairs, exactly as in the earlier analysis. A forecast is a correct call when it crosses the same cutoff in the same direction. Above addition can describe a smaller-than-expected decrease as well as a larger-than-expected increase. [Previous error analysis](model_plans_normanErrorDirections.md)

| Measured event | Model | Hits / measured | Recall | False calls | Precision |
|---|---|---:|---:|---:|---:|
| Above addition | Calibrated sum | 20 / 187 | 10.7% | 3 | 87.0% |
| Above addition | Sum + tree | 24 / 187 | 12.8% | 7 | 77.4% |
| Below addition | Calibrated sum | 3 / 170 | 1.8% | 4 | 42.9% |
| Below addition | Sum + tree | 6 / 170 | 3.5% | 4 | 60.0% |

The tree made 31 upward calls and 10 downward calls. To check whether it ranked better candidates, we limited both models to the calibrated sum's call count within each held fold and direction. We ranked forecasts by signed distance from raw addition divided by the program's cutoff. With **23 upward calls**, each model recovered **20** measured events. With **seven downward calls**, the tree recovered **four** and calibration **three**. The equal-count check is descriptive. Only a few distinct pairs supplied correct calls, and the same pair can move several related programs. [Signed-event counts](../../stats/model_trees/model_trees_signedEvents.csv) · [Equal-count comparison](../../stats/model_trees/model_trees_equalCallRecovery.csv) · [Shared and unique correct calls](../../stats/model_trees/model_trees_eventOverlap.csv)

For the 357 measured large departures, tree MAE fell from 1.329 to 1.282 relative to calibration. For the other 2,971 primary observations it rose from 0.446 to 0.462. This helps explain how the tree could improve forecasts at the extremes while worsening overall performance. Severity is known only after observing the double. Selecting the model according to the eventual severity would use information unavailable at prediction time. A biological mechanism for the remaining departures would need independent functional evidence. [Errors by measured magnitude](../../stats/model_trees/model_trees_severityErrors.csv)

## Reproduce and check

The [Run All notebook](../../books/input_terms/input_terms_normanNonlinear.ipynb) refits the inner and outer folds from the archived Norman development table, scores departures and regenerates the figure on CPU. Use the repository's `retrieval` dependency set for the tested scikit-learn version. The notebook writes to a temporary directory. The commands below regenerate the published files in place.

```sh
PYTHONPATH=src python -m cdse_panel.program_nonlinear.fit_norman_tree
PYTHONPATH=src python -m cdse_panel.program_nonlinear.evaluate_norman_tree
PYTHONPATH=src python -m cdse_panel.program_nonlinear.compare_call_budgets
PYTHONPATH=src python -m cdse_panel.program_nonlinear.plot_nonlinear_comparison
```

An independent implementation reproduced all five depth choices and all 4,056 primary and sensitivity forecasts to numerical precision. The evaluation also reproduced the 195 fold-specific program cutoffs and all archived observed and calibrated event labels. All analyzed double outcomes came from the 104 Norman development pairs. Joung’s outcomes stayed sealed. [Fit receipt](../../stats/model_trees/model_trees_fitManifest.json) · [Evaluation receipt](../../stats/model_trees/model_trees_evaluationManifest.json)
