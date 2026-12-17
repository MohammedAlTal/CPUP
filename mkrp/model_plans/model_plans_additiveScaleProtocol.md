# Which RNA scale makes addition a better reference?

## Comparison fixed before the scale analysis

Use the same 104 Norman K562 development doubles, 105 single-activation conditions, five pair folds, 32 primary programs and seven sensitivity programs as the feature ablation. Neither forecast has learned parameters. The folds define training-only thresholds for large departures. Compare the two forecasts against the same observed double within each scoring system. [Earlier error analysis](model_plans_normanErrorDirections.md) · [Frozen program definitions](../panel_plans/panel_plans_sharedPanelFreeze.md)

## Two forecasts for each marker

Use pseudobulk counts per million endogenous RNA counts (CPM) and the frozen offset of 0.05 CPM. Let A and B be the single-activation CPMs. Let Cₐ and Cᵦ be their lane-matched S-control references. C is the corresponding D-control reference for the double, and Y is the measured double CPM. Lane matching uses each condition's library totals and its own control pool. Both forecasts use the same double-reference C to express the prediction in the assay that measures Y. Y itself is only used for evaluation.

| Rule | Expected double CPM before enforcing the physical boundary |
|---|---|
| Add absolute RNA changes (linear CPM) | C + (A − Cₐ) + (B − Cᵦ) |
| Add log2 RNA shifts | (C + 0.05) × [(A + 0.05)/(Cₐ + 0.05)] × [(B + 0.05)/(Cᵦ + 0.05)] − 0.05 |

For example, with a common reference of 100 CPM and singles at 150 and 200 CPM, the linear forecast is 250 CPM. The log-additive forecast is approximately 300 CPM. Apply both rules per marker before taking program means.

## Accuracy and the zero boundary

For the primary physical comparison replace a negative predicted CPM by zero for either rule. Count extrapolations and report their effect on the ranking. Repeat on the identical subset of pair–program observations for which **every** marker prediction was nonnegative under both rules. Keep the original unbounded log-addition score as an archive check, and retain unbounded native CPM predictions for sensitivity analysis.

- **Primary readout.** For each program average its equally weighted marker log2[(level + 0.05)/(C + 0.05)] values, using either the measured or predicted levels. Divide by the existing program single-response RMS scale (floor 0.05). This reproduces the earlier observed RNA endpoint.
- **Native CPM readout.** Average marker CPM shifts (level − C) within each program and divide by the positive RMS of that program's 105 observed single CPM shifts. Absolute changes in high-abundance transcripts can have greater influence here. Compare the two models within each readout. The normalized error numbers across the two readouts refer to different biological summaries.
- **Unit of evaluation.** Average absolute errors across primary programs within each pair, then average across pairs. Report sensitivity programs separately. Report the difference in MAE (linear minus log) and 95% percentile intervals from 10,000 paired whole-pair bootstrap draws, seed 4480. A pair may share a parent with other pairs. These intervals describe this development sample.

## Large departures that persist

Compute observed minus predicted program response. For each program, fold, scoring system and forecast, calculate the 90th percentile of absolute residuals on the other four folds. Label a response above or below only when it strictly exceeds that cutoff in the corresponding direction.

1. Change the forecast only, keeping the log RNA readout fixed. Count responses called large in the same direction under both forecasts and show which calls depend on the rule.
2. Compare each rule on its native readout: the original log forecast and log measurement versus the physical linear forecast and native CPM measurement. This also allows the influence of abundant markers to change.
3. For the most stringent list, require the same signed event for both physical forecasts on **both** readouts. Rank examples within each direction by the smallest of their four absolute residual-to-cutoff ratios. List the exact gene pair and RNA program, fold, cutoffs and boundary status so individual responses are traceable.

All of these comparisons use the same Norman development cells. Persistence across scales describes robustness to the measurement choices. Independent replication and functional measurements would be needed to infer a biological interaction mechanism. Joung outcomes are outside this experiment.
