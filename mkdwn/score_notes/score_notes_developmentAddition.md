# How closely did the single responses add up?

This development checkpoint preceded the [completed v1 test](score_notes_v1Test.md).

For each frozen development pair, we summed the two measured single-gene RNA shifts and compared that forecast with the observed double-activation shift. Across 104 pairs and four primary programs, the mean standardized absolute error was **0.524**. A value of 1 would correspond to an average miss of one program-specific single-response scale. This is a development benchmark. A fitted correction still needs evaluation on the locked pairs. [Measured versus additive shifts](../../stats/train_addit/train_addit_developmentAddition.csv) · [Metric table](../../stats/train_addit/train_addit_developmentMetrics.csv)

| Program | Native MAE (log₂ units) | Single-response RMS (log₂ units) | Standardized MAE |
|---|---:|---:|---:|
| G1/S replication | 0.121 | 0.186 | 0.655 |
| MHC-I assembly and loading | 0.194 | 0.323 | 0.601 |
| Glycolytic and lactate enzymes | 0.107 | 0.226 | 0.473 |
| Erythroid output | 0.248 | 0.679 | 0.365 |

Erythroid output had the largest mean absolute error in native units. It also had the largest root mean square (RMS) shift across single activations. Relative to that scale, addition tracked it most closely. G1/S had the largest standardized error and the lowest previously measured split-half rank repeatability. Those observations alone cannot separate measurement noise from predictable departures from addition. [Error figure](../../stats/train_addit/train_addit_figuresAdditionErrors.svg) · [Single-response repeatability](../panel_notes/panel_notes_singleResponseResults.md)

## Reading one forecast

For **DUSP9 + SNAI1**, addition predicted a G1/S shift of **+0.035** and the observed double shifted **−0.687** log₂ units (158 cells). The residual, observed minus additive, was **−0.722**. This pair had the largest standardized error averaged across the four programs. It illustrates where a future correction would have room to help. The three labeled examples in the figure were chosen after scoring by their lowest, lower-median and highest pair errors. [Named examples](../../stats/train_addit/train_addit_figuresAdditionExamples.svg) · [Errors for all 104 pairs](../../stats/train_addit/train_addit_developmentPairErrors.csv)

## Measurement and verification

The development labels use 28,281 double-activation cells and 2,425 D reference controls across eight technical lanes. For each pair, sum gene counts and whole-transcriptome library sizes. Weight the eight D-control lane CPMs by that pair’s share of library UMIs in each lane. For each marker, subtract the log₂ matched-control CPM from the log₂ double CPM, adding 0.05 CPM before each logarithm. Average those shifts over the fixed program markers. The detailed tables retain all 21 primary markers and the lane numerators and denominators. Only development and D-control barcodes entered the marker count reduction. [416 observed shifts](../../stats/train_addit/train_addit_developmentLabels.csv) · [2,184 marker shifts](../../stats/train_addit/train_addit_developmentMarkerEffects.csv) · [Lane and control counts](../../stats/train_addit/train_addit_developmentLaneCounts.csv)

The addition rule takes its inputs solely from the published S-referenced single scores. We interpreted eligible singles in the scale definition as all 105 measured single-target conditions passing the 30-cell threshold. Each target contributes once. For each program, divide absolute error by the root mean square (RMS) of those 105 shifts with a 0.05 floor. Average the four errors per pair, then average the 104 pairs equally. A pair measured in 100 cells has the same weight in this metric as a pair measured in 500. [Four scales and denominators](../../stats/train_addit/train_addit_singleScoreScales.csv) · [Signed scoring rule](../panel_notes/panel_notes_responseScoring.md)

The separate locked-test file contains the two parent scores and their sums for 27 pairs × four programs. It is ready to join to the other forecasts at final evaluation. The development comparison and forecast files retain the canonical pair keys. [108 prediction-only test rows](../../stats/train_addit/train_addit_lockedTestAddition.csv) · [Frozen split](score_notes_pairSplit.md)

An independent calculation from the original GEO count matrix reproduced all 17,640 lane-by-marker count totals, all 416 development labels and the reported errors. A separate check reproduced all 108 locked forecasts from the parent singles. A clean local notebook run reproduced all eight CSVs, four figure files and the manifest byte for byte in 48 seconds with cached GEO inputs.

Run `PYTHONPATH=src python3 -m cdse_panel.development_addition_cli` from the project root or select **Run all** in the standalone notebook. The default CLI output directory is `results/development_addition/`. [Run-all notebook](../../books/assay_count/assay_count_measureNormanDevelopmentAddition.ipynb) · [Input and output checksums](../../stats/train_addit/train_addit_manifest.json) · [Draft map](../README.md)
