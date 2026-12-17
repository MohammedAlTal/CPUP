# Which programs account for the uncertainty in Norman cell cycle and DNA repair?

## Fixed experiment

Decompose the previously observed Wessels → Norman group result on the same 104 development pairs, five pair folds, 40 archived nested training draws, 12 budgets and opposite-cell RNA scores. Preserve all seven hidden scores in the existing roster. Glycolysis + G1/S is the primary measured panel. E2F + G2/M is a sensitivity analysis. The trained Wessels ensemble, local residual ridge, local-only ridge and raw parental addition retain their prior definitions. No new genes, model tuning, external outcomes or historical Norman test pairs enter. [Parent group result](model_plans_groupAdaptationResults.md) · [Original training and scoring rules](model_plans_localAdaptationProtocol.md)

## Program-level accuracy

Report standardized mean absolute error for adaptation, local-only training and raw addition per program at every budget. Contrast adapted error with both comparators on the same evaluation pairs. For each program, let S be frozen source error and L be full-budget local-only error. Define its recovery margin as 0.1S + 0.9L minus adapted error. Larger margins favor recovery. When S exceeds L, evaluate the first sustained average and supported 90% recovery budgets. If S is already at or below L, mark percentage recovery undefined and retain signed errors and margins for explaining the group average. Use 4,000 common fold-stratified whole-pair bootstrap resamples after averaging the training draws. Adjust one-sided recovery bounds jointly across the seven programs and twelve budgets within each assay. Use pointwise paired 95% intervals for exploratory model contrasts.

## What it means to drive uncertainty

Focus on the full budget of 83–84 local pairs per fold, where the seven-program average first crossed the target. Keep all budgets in the tables. Distinguish a program pulling the group average below its target from a program making the group's estimate less precise.

- **Contribution to the mean.** Divide each program's signed recovery margin by seven. These seven values must sum to the previously measured group margin. Programs with a negative contribution pull the group away from recovery.
- **Contribution to sampling variance.** For each common bootstrap resample, calculate each program's margin and the group average. Allocate the group's variance by the covariance of each program's one-seventh contribution with the group, divided by the group's variance. These percentages sum to 100 when the group variance is positive. They can be negative if a program offsets variation in the others. This accounts for programs evaluated on the same pairs.
- **Leave one program out.** Omit each program from scoring in turn. Recompute the six remaining programs' group target, mean margin, and joint uncertainty bound. Retain the other five biological groups and all twelve budgets in the original group-level comparison. Re-estimate the common critical value for each such comparison. Report whether any single omission changes the conclusion. These are descriptive sensitivity checks on an already selected group. They do not redefine the biological panel.

Verify that averaging the seven program errors reproduces the archived group errors, and that the intact group margin and lower bound reproduce the published-in-repository group table. Show the three models' full-budget errors and the attribution results in a labeled heatmap. These results describe measured RNA programs and statistical influence on this screen.
