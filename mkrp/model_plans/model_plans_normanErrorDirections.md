# Where does the calibrated sum miss?

[Program links in crossed-half signed errors](../../stats/assay_split/assay_split_networksFiguresDirectionErrors.png) · [Network definitions and full edge tables](model_plans_normanProgramNetworks.md)

Across 104 development pairs, calibration helped when opposite-direction singles produced a double below addition. It hurt when the double landed above addition in the full-cell measurements. **Only the first pattern repeated when separate cells defined the groups and measured the errors.** This matters because the measured double enters both the group label and the error in the first comparison. [Labeled figure](../../stats/error_signs/error_signs_figuresDirectionErrors.png) · [Run All notebook](../../books/input_terms/input_terms_normanDirectionErrors.ipynb)

![Prediction errors by parent direction and measured departure, with disjoint-cell check](../../stats/error_signs/error_signs_figuresDirectionErrors.png)

*A and B compare raw addition with the calibrated sum among 104 development pairs and 32 primary programs. Above and below refer to the measured double relative to addition. C restricts to opposite-direction singles with an above-addition double. The pooled bar uses all cells for grouping and scoring. A → B and B → A group on one half and measure error on the other. Positive values mean calibration lowered MAE.*

## Read the four groups

For each pair and each RNA program, classify the singles by whether their measured marker shifts have the same or opposite signs. Then compare the **measured double** with the **sum of the measured singles** on the signed log2 RNA scale. For example, a measured shift of −0.2 is above an additive forecast of −0.5 even though the program decreased. Either single at exactly zero has a separate label, as does a double within 10⁻¹² scaled units of addition. No primary observation met either tie rule.

| Single shifts | Double relative to addition | Pair–program observations | Distinct pairs | Addition MAE | Calibrated MAE | Average calibrated miss |
|---|---|---:|---:|---:|---:|---|
| Same direction | Above | 1,256 | 104 | 0.565 | 0.481 | Under by 0.389 |
| Same direction | Below | 989 | 103 | 0.603 | 0.564 | Over by 0.456 |
| Opposite directions | Above | 463 | 92 | 0.499 | 0.603 | Under by 0.588 |
| Opposite directions | Below | 620 | 101 | 0.714 | 0.521 | Over by 0.391 |

MAE is the mean absolute prediction error in units of the program's typical single-target response. Within a group we average endpoints for each pair, then give each contributing pair equal weight. A pair can appear in several groups because its programs respond differently. All 3,328 primary observations are accounted for. The seven sensitivity programs are reported separately. Each prediction used the calibrated-sum fit from that pair's held-out fold. [Complete group statistics and intervals](../../stats/error_signs/error_signs_errorStrata.csv) · [Every pair and program, including native RNA units](../../stats/error_signs/error_signs_pairProgramErrors.csv) · [Original feature ablation](model_plans_normanFeatureAblation.md)

## What the sign comparison reveals

**Parent direction alone separated errors weakly.** Averaged over above and below, calibrated error was 0.537 for same-direction singles and 0.573 for opposite-direction singles. The difference of 0.036 had a whole-pair bootstrap interval from −0.015 to +0.087. Within the opposite-direction group, calibration increased above-addition error by 0.105 (95% interval 0.072 to 0.137) and decreased below-addition error by 0.193 (0.154 to 0.231). These are descriptive intervals for fixed predictions in this development set. The folds share training pairs and some pairs share a parent. [Contrasts](../../stats/error_signs/error_signs_directionContrasts.csv) · [Leave-one-parent-out comparisons](../../stats/error_signs/error_signs_parentOmission.csv)

**Both singles rising and both falling can give different results.** Of the 1,256 same-direction, above-addition observations, 1,171 had two falling singles. Among the 85 with two rising singles (51 pairs), calibrated error was 0.800 versus 0.488 for raw addition. This smaller subgroup illustrates how the pooled cell can conceal a miss. It is an exploratory breakdown.

**One example in native units.** For the G1/S replication markers, FEV alone shifted the score by +0.189 and MAP7D1 alone by −0.111. Addition forecast +0.079, calibration forecast −0.007, and the measured double was +0.103. The calibrated model missed the modest increase in marker RNA. This example is nearest the median signed miss among the opposite/above G1/S observations. Whether the cells entered S phase would require a separate measurement. [Pair-level measurements](../../stats/error_signs/error_signs_pairProgramErrors.csv)

## Does the miss repeat in different cells?

We divided eligible single, double and reference cells into disjoint halves within each condition and lane. Half A assigned parent signs and the above/below label. Half B supplied new parent inputs and the measured double for the error calculation. We then reversed the halves, applying the same stored fold coefficients and endpoint scales both ways. Recombining the raw counts reproduced the original parents, double measurements and calibrated forecasts for all 4,056 primary and sensitivity observations. [Split receipt](../../stats/error_signs/error_signs_robustnessManifest.json)

| Opposite-direction group | A labels, B scores · addition → calibrated MAE | B labels, A scores · addition → calibrated MAE |
|---|---:|---:|
| Above addition | 0.962 → 0.885 | 0.776 → 0.729 |
| Below addition | 0.900 → 0.791 | 0.892 → 0.733 |

For the full primary panel, the above/below label agreed across halves for **63.9%** of observations after averaging within pair. The halves have fewer cells and noisier marker scores. The opposite/above disadvantage disappeared in both directions of this one technical split. Those observations warrant study, but the available RNA does not establish a reproducible class of biological interactions that raw addition predicts better. [Crossed results for every group](../../stats/error_signs/error_signs_robustnessStrataChecks.csv)

## Small singles and large departures

- **Small singles.** We set a separate noise threshold for each program from the RMS difference between its two half-cell scores over all 105 singles, divided by two to approximate one full-score sampling error. Requiring both parents to exceed this threshold in absolute value retained 1,782 primary observations. In the remaining opposite/above group, calibration still increased the full-cell error from 0.520 to 0.632. This removes small parent shifts but leaves the same measured double in the label and the error. [Thresholds](../../stats/error_signs/error_signs_robustnessThresholds.csv)
- **Large departures.** For each program and held-out fold, we used the other four folds to set the 90th percentile of the absolute measured departure from addition. Across 357 primary observations above their respective thresholds, calibrated MAE was 1.329 versus 0.446 for the other 2,971. Selecting on observed magnitude favors large measured misses. This is a retrospective severity comparison. [Errors by departure size](../../stats/error_signs/error_signs_robustnessStrataChecks.csv)
- **Could we flag those events from the singles?** Applying the same thresholds to the calibrated forecast's departure from raw addition, the model correctly flagged 20 of 187 large upward departures (11% recall, 20 correct among 23 calls) and 3 of 170 large downward departures (2% recall, 3 correct among 7 calls). These fractions count pair–program observations. Predicting average RNA shifts was easier than identifying individual large departures. [Signed event counts](../../stats/error_signs/error_signs_robustnessSignedEventRecovery.csv)

## Reproduce

Run the [review notebook](../../books/input_terms/input_terms_normanDirectionErrors.ipynb) from a repository checkout to check the central results against the saved data. The CLI rebuilds the full diagnostic and its figure. Only the second command needs the local Norman raw H5AD. The eligible-cell list is restricted to the development pairs, single targets and their S and D reference controls. The analysis used no Joung expression or historical Norman test outcomes.

```sh
PYTHONPATH=src python -m cdse_panel.program_errors.evaluate_directions
PYTHONPATH=src python -m cdse_panel.program_errors.check_direction_sensitivity
PYTHONPATH=src python -m cdse_panel.program_errors.plot_direction_errors
```
