# What helped predict the double activations?

[Program links recovered by the two ridge forecasts](../../stats/assay_split/assay_split_networksFiguresFeatureAblation.png) · [Network definitions and full edge tables](model_plans_normanProgramNetworks.md)

**Calibrating the sum of the parents cut mean absolute error by 13.2% on the 32 primary RNA programs.** It improved the forecast for 85 of the 104 development pairs. Adding both the absolute difference and the product changed the error by less than 0.001 beyond calibration. I would carry the calibrated sum forward as the reference for future tests of nonlinearity. [Prefit protocol](model_plans_featureAblationProtocol.md) · [Frozen biological readouts](../panel_plans/panel_plans_sharedPanelFreeze.md)

## Five forecasts on the same pairs

We measured both parents separately and predicted the double's marker RNA shift. Every fitted prediction came from a model trained on the other four development folds. Error is expressed as a fraction of a program's typical single-target response, with a floor of 0.05 log2 units on that scale. Every pair contributes equally. Lower is better. [Pair-level errors](../../stats/input_terms/input_terms_pairErrors.csv)

| Forecast | Primary MAE · 32 programs | Sensitivity MAE · 7 programs |
|---|---:|---:|
| Add the singles | 0.62220 | 0.72036 |
| Calibrate their sum | 0.54033 | **0.60854** |
| Sum + absolute difference | 0.54022 | 0.61585 |
| Sum + product | 0.54373 | 0.61302 |
| Sum + absolute difference + product | **0.53995** | 0.61787 |

Calibration lowered primary MAE in every fold. Its average reduction versus raw addition was **0.08187** (paired 95% bootstrap interval **0.05837 to 0.10680**). Against the calibrated sum, adding both features reduced error by **0.00037** (interval **−0.00751 to +0.00809**). The richer model improved 53 pairs and worsened 51. Omitting each parent's pairs from the score in turn changed the sign of this small advantage. The calibrated sum also gave the lowest error across the seven sensitivity readouts evaluated on the same pairs. [All paired contrasts](../../stats/input_terms/input_terms_pairedContrasts.csv) · [Influence of each parent](../../stats/input_terms/input_terms_parentOmission.csv)

![Overall forecast error and incremental improvement by development fold](../../stats/input_terms/input_terms_figuresFeatureErrorByFold.png)

*A shows mean absolute error over 104 held-out pairs and 32 primary programs. Each error unit is the program’s root-mean-square response across 105 singles, with a minimum scale of 0.05 log₂. B shows the reduction in error relative to the calibrated sum for each held-out fold. Teal indicates an improvement. Difference is the absolute gap between the single responses, and product multiplies the two signed responses.*

## What the programs show

- **Size of the response.** Calibration improved MAE for 31 of the 32 primary programs. In 159 of 160 program-by-fold fits, the fitted double response increased by less than one unit per unit increase in the raw parent sum (median slope 0.73, with an intercept). That pattern is consistent with raw addition typically overstating the size of the RNA response. Several biological or measurement processes could produce it. [Fold-specific coefficients](../../stats/input_terms/input_terms_foldFits.csv)
- **ATP synthase.** For the newly recovered complex V readout, addition scored 0.5806, the calibrated sum 0.3869 and the full model 0.4065. The measured quantities are shifts in the RNA for 15 nuclear-encoded subunits. Establishing a change in ATP synthesis would require a functional assay. [Complex V marker audit](../../stats/panel_fixed/panel_fixed_aliasAudit.csv) · [Human complex V reaction](https://reactome.org/content/detail/R-HSA-163210)
- **Integrated stress and cell cycle.** These illustrate the largest gain and loss from the full model across the primary endpoints. Integrated stress response error fell from 0.4827 to 0.4421, while G2/M error rose from 0.7016 to 0.7317. The contrast gives a hypothesis for follow-up about where unequal parent responses are informative. Both examples were identified after comparing all programs. [All program scores, including native log2 error](../../stats/input_terms/input_terms_programMetrics.csv)

![Feature gains and losses for every frozen program](../../stats/input_terms/input_terms_figuresFeatureGainByProgram.png)

*Rows are the 32 primary and seven sensitivity programs. Each cell gives the calibrated sum’s MAE minus the expanded model’s MAE over 104 held-out predictions. Teal marks lower error and rust marks higher error on a common zero-centered scale. [Exact program-level errors](../../stats/input_terms/input_terms_programMetrics.csv) · [Marker counts and full names](../../stats/panel_fixed/panel_fixed_endpoints.csv)*

## What was checked

- The marker decisions, roles, folds, feature definitions and penalty were fixed before fitting. The experiment used 47,269 single-activation cells, 28,281 development-double cells and two disjoint reference pools of 2,425 cells each. The 27 historical Norman test pairs and Joung expression outcomes were outside the run. [Freeze commit](https://github.com/MohammedAlTal/CPUP/commit/0814989ced07503bea6ab84d6dbe05f9c6ae0a23) · [Run receipt and hashes](../../stats/input_terms/input_terms_manifest.json)
- Single-target scores reproduced the existing release for all 29 unchanged definitions. The G1/S and glycolytic program measurements and full-model predictions also reproduced the earlier development analysis to numerical precision. An independent scikit-learn ridge fit reproduced all 20,280 saved forecasts within 1.5 × 10⁻¹⁴ scaled units. The notebook uses an additional least-squares implementation to check each forecast. [Run All notebook](../../books/input_terms/input_terms_normanProgramAblation.ipynb)
- The 32 primary programs include 749 distinct genes across 787 marker memberships. Thirty-seven genes appear in multiple programs. The bootstrap therefore keeps a pair's programs together. It describes uncertainty in the fixed development predictions. Shared parents, overlapping training folds and a single cell line limit inference to other conditions.

## Reproduce locally

Run the notebook from a clone with the project dependencies installed to refit on the committed measurement table. Regenerating measurements from raw RNA requires the Norman counts file `data/h5ad/norman_2019_raw.h5ad`. Both routes run on CPU. The two commands below regenerate the development result tables and figures.

```sh
PYTHONPATH=src python -m cdse_panel.program_ablation.evaluate_features
PYTHONPATH=src python -m cdse_panel.program_ablation.render_ablation_figures
```

The subsequent error analysis tested where the calibrated sum misses, including opposite-direction singles and large measured departures. [Error analysis and disjoint-cell check](model_plans_normanErrorDirections.md) · [Remaining nonlinear checks](model_plans_nonlinearity.md)
