# Main figures and comparisons

> **Supplement to the earlier manuscript.** The [revised team report (PDF)](../study_paper/study_paper_report.pdf) has its own selection and numbering of figures.

The five questions and their order were chosen before scoring the expanded program-event forecasts. Each main figure stays in the draft irrespective of the direction of the comparison. Earlier figures and measured outcomes were already known. The first three figures use the two single perturbations as inputs at prediction time. The fourth supplies an additional measurement of the double. The fifth describes a measured case.

| Figure | Question and cohort | Comparator and reported unit |
|---|---|---|
| 1 | Can we forecast the four original Norman programs on the 27 pairs reserved for v1? | Ridge, addition and the penalized versus ordinary ensemble. Report pair-averaged scaled absolute error and whole-pair uncertainty. [Figure](../../stats/study_plots/study_plots_pairForecasts.png) · [Scores](../../stats/model_tests/model_tests_modelMetrics.csv) |
| 2 | Which 70 auxiliary genes forecast the 32 program responses on 104 Norman or 136 Wessels pairs under whole-target holdout? | Compare high variance with co-response center selection after shuffling both pools. Report within-screen scaled error and a whole-pair interval. [Figure](../../stats/ranks_knock/ranks_knock_figuresNormanWesselsGeneSelection.png) · [Scores](../../stats/ranks_knock/ranks_knock_screenComparison.csv) |
| 3 | Which pairs and programs show large observed departures from log addition on the five development folds in each screen? | Rank held-out pair–programs using calibrated addition, ridge and partner weighting. Show precision, recall and prevalence under training-defined event rules, including both screens irrespective of ordering. [Design](../../mkdwn/model_plans/model_plans_processRanking.md) |
| 4 | What does measuring 13 genes in cells receiving the double add to predictions of 30 other programs in separate cells? | On the same pairs, compare the same ridge or penalized ensemble with and without that measurement. Report scaled error reduction and whole-pair uncertainty. [Figure](../../stats/panel_score/panel_score_figuresMeasuredPanelGain.png) · [Scores](../../stats/panel_score/panel_score_overall.csv) |
| 5 | What repeated for MED22 + MED24 in Wessels? | Compare actual and additive RNA shifts, the two guide orders, reference assignments and marker contributions for a previously selected case. [Figure](../../stats/media_trace/media_trace_figuresGuideOrderMarkers.png) · [Marker evidence](../../stats/media_trace/media_trace_eventSummary.csv) |

The SHERLOCK and Ahlmann-Eltze gene-level tasks, gene-level event retrieval, embedding readouts, panel rotation, transfer, nonlinear predictors and network controls are supporting analyses. Their source tables, cohorts and metrics are indexed separately in the supplement.
