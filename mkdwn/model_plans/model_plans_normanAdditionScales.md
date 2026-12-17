# Which scale predicts the double activations better?

[Program links under the two additive rules](../../stats/assay_split/assay_split_networksFiguresAdditionScales.png) · [Network definitions and full edge tables](model_plans_normanProgramNetworks.md)

**Use addition of log2 RNA shifts as the reference for the 32 primary Norman programs.** It predicted the doubles better than adding absolute changes in counts per million (CPM), even when errors were measured in CPM. Among the original 357 large departures from log addition, 192 stayed large in the same direction under both forecasting rules and both ways of measuring the program. They span 51 of 104 development pairs and all 32 primary programs. [Labeled figure](../../stats/shift_scale/shift_scale_figuresAdditionScales.png) · [All 192 named departures](../../stats/shift_scale/shift_scale_primaryPersistent.csv)

![Prediction errors on two common readouts and persistence of departures above and below addition](../../stats/shift_scale/shift_scale_figuresAdditionScales.png)

*A compares mean absolute errors for the same 104 pairs and 32 primary programs, normalized by typical single-gene responses on each readout. B starts with 187 above-addition and 170 below-addition events on log₂ RNA. The three groups compare forecasts on a common log₂ readout, on each rule’s native readout, or under both rules on both readouts. The fractions above the bars give the number qualifying in the original direction divided by the number originally called.*

## The scale changes the expected double

Suppose a marker starts at 100 CPM and its two single activations produce 150 and 200 CPM. Adding the absolute changes predicts 250 CPM. Adding log shifts combines the two relative changes and predicts approximately 300 CPM. We made both forecasts for each marker first, then combined the markers using the frozen program weights. Both forecasts used the same lane-matched control reference for the double. This uses the assay's lane composition and control RNA. The double's own marker expression supplies the outcome. [Formulas and specification fixed before measuring the comparison](model_plans_additiveScaleProtocol.md)

## Accuracy across the 104 pairs

| Readout used to score both forecasts | Log2 addition | Linear CPM addition | Linear minus log, paired 95% interval |
|---|---:|---:|---:|
| Mean marker log2 shift | **0.6222** | 0.6783 | +0.0561 (+0.0292 to +0.0928) |
| Mean marker CPM shift | **0.5273** | 0.5490 | +0.0217 (+0.0109 to +0.0339) |

Each entry is mean absolute error in units of the program's typical single-activation response on that readout. Compare forecasts **within a row**. A large absolute change in one abundant transcript can contribute more to the CPM mean. Each pair receives equal weight, and the bootstrap resamples whole pairs. Log2 addition had lower mean error in every fold on both readouts. Across the seven separately designated sensitivity programs, log2 addition also won on the log readout. On the CPM readout linear addition had a small numerical advantage (0.5563 versus 0.5633) and the interval for the difference included zero. [Scores and intervals](../../stats/shift_scale/shift_scale_scaleErrors.csv) · [Fold scores](../../stats/shift_scale/shift_scale_foldErrors.csv) · [Program scores in native units](../../stats/shift_scale/shift_scale_programErrors.csv)

**Negative CPM forecasts did not drive the primary result.** Fourteen of 77,896 distinct primary pair–marker linear forecasts fell below zero and were set to zero. They affected 13 program observations. All log-additive forecasts were nonnegative. On the remaining 3,315 primary observations, log2 addition still had lower error on both readouts. [Boundary counts](../../stats/shift_scale/shift_scale_boundarySummary.csv) · [Individual extrapolations](../../stats/shift_scale/shift_scale_boundaryMarkers.csv)

## Which departures persisted?

A large departure exceeded the 90th percentile of absolute departures for its program among the **other four folds**. Each forecast and readout had its own cutoff. Persistence required the measured double to land on the same side of both expectations. The table starts with the 187 above-addition and 170 below-addition responses from the earlier log analysis. [Signed overlap and denominators](../../stats/shift_scale/shift_scale_eventOverlap.csv)

| Comparison | Above | Below | Total | Distinct pairs |
|---|---:|---:|---:|---:|
| Change the forecast, keep the log2 readout | 171 | 124 | 295 | 64 |
| Assess each forecast on its native readout | 137 | 87 | 224 | 55 |
| Require agreement under both forecasts on **both** readouts | **115** | **77** | **192** | **51** |

Four of the 192 involved a marker whose linear forecast reached the zero boundary. The table flags those rows. Each named response is one pair and one program. Several programs can respond to the same pair and some share markers. Here, persistence describes robustness to the choice of scale in the same cells. [Ranked primary list with observed and predicted shifts](../../stats/shift_scale/shift_scale_primaryPersistent.csv) · [Full residuals, cutoffs and labels](../../stats/shift_scale/shift_scale_eventLabels.csv)

- **Strongest above both expectations — CEBPA + CEBPB.** Kinetochore and checkpoint RNA stayed close to control (+0.010 log2). Log2 addition predicted −0.473 and linear addition predicted −0.540 on that same readout. The unexpected result was the absence of the predicted drop. Even its smallest departure across the four comparisons was 2.43 times the applicable cutoff.
- **Strongest below both expectations — CBFA2T3 + FEV.** Cytosolic ribosomal protein RNA decreased by −0.490 log2, compared with forecasts of −0.140 and −0.131. Its smallest departure was 3.24 times its cutoff. This is a measured RNA decrease. Establishing a change in protein synthesis would require a functional assay.

Changing the readout can also reverse an interpretation. For CEBPA + CEBPB, Pol II and initiation-factor RNA was classified below its log-additive expectation on the log readout and above its linear expectation on the CPM readout. A single direction for that program would obscure its dependence on the scoring definition. [All calls for each pair and program](../../stats/shift_scale/shift_scale_eventLabels.csv)

## Reproduce

The [CPU Run All notebook](../../books/input_terms/input_terms_normanAdditionScales.ipynb) rebuilds the forecasts, errors, named lists and figure from the committed marker-level CPM archive. It requires the repository's cohort dependencies. Run the following from the repository root to reconstruct the same outputs from the local Norman raw H5AD.

```sh
PYTHONPATH=src python -m cdse_panel.addition_scales.measure_scale_forecasts
PYTHONPATH=src python -m cdse_panel.addition_scales.evaluate_scale_check
PYTHONPATH=src python -m cdse_panel.addition_scales.plot_scale_comparison
```

The reconstructed log measurements and baseline forecasts reproduced the previous Norman scores to numerical precision. The analysis also reproduced all 195 original program/fold cutoffs and all 4,056 original event classifications across primary and sensitivity programs. Independent calculations confirmed all 192 strict primary identities. All double outcomes in this comparison came from the Norman development split. Joung stayed sealed. [Measurement receipt](../../stats/shift_scale/shift_scale_measurementManifest.json) · [Evaluation receipt](../../stats/shift_scale/shift_scale_evaluationManifest.json)
