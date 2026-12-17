# Figure guide

> **Supplement to the earlier manuscript.** The [revised team report (PDF)](../study_paper/study_paper_report.pdf) has its own selection and numbering of figures.

## Five figures in the registered computational replay

The table follows the original figure register. The course manuscript numbers its figures in reading order. [Course manuscript](../first_draft/paper_manuscript_draft.md) · [Course appendix](suppl_notes_appendix.md) · [Original figure register](suppl_notes_headlineRegister.md)

| Figure | Pair or target cohort | Figure, underlying score and runnable notebook |
|---|---|---|
| 1. Parent-only forecasts | Historical Norman 27, four programs | [Figure](../../stats/study_plots/study_plots_pairForecasts.png) · [Test error](../../stats/model_tests/model_tests_modelMetrics.csv) · [Run All](../../books/study_plots/study_plots_normanPublicationFigures.ipynb) |
| 2. Gene selection | 70 Norman or 24 Wessels whole-target holdouts, 32 programs | [Figure](../../stats/ranks_knock/ranks_knock_figuresNormanWesselsGeneSelection.png) · [Pair-weighted scores](../../stats/ranks_knock/ranks_knock_screenComparison.csv) · [Norman Run All](../../books/genes_ranks/genes_ranks_normanVarianceSelection.ipynb) · [Wessels Run All](../../books/genes_ranks/genes_ranks_wesselsVarianceSelection.ipynb) |
| 3. Large program departures | 104 Norman and 136 Wessels pairs, 32 outputs each | [Figure](../../stats/event_score/event_score_figuresProgramEventRecovery.png) · [Counts, precision, recall and AP](../../stats/event_score/event_score_metrics.csv) · [Run All](../../books/event_score/event_score_programEventForecasts.ipynb) |
| 4. Measured-panel forecasts | Same development pairs, 13 input markers in separate cells from 30 hidden programs | [Figure](../../stats/panel_score/panel_score_figuresMeasuredPanelGain.png) · [Scores](../../stats/panel_score/panel_score_overall.csv) · [Run All](../../books/panel_graph/panel_graph_crossPanelForecasts.ipynb) |
| 5. Mediator knockdown | Selected Wessels pairs, reciprocal guide orders and alternative reference groups | [Figure](../../stats/media_trace/media_trace_figuresGuideOrderMarkers.png) · [Four events](../../stats/media_trace/media_trace_eventSummary.csv) · [Run All](../../books/media_pairs/media_pairs_wesselsMediatorMarkers.ipynb) |

[Main paper](../first_draft/paper_manuscript_draft.md) · [Prescoring figure register](suppl_notes_headlineRegister.md) · [Supplement and source review](suppl_notes_appendix.md) · [Clean replay](../../mkdwn/usage_notes/usage_notes_manuscriptReplay.md)

## Supporting figures from earlier analyses

| Question | Main figure | How to describe it |
|---|---|---|
| Does correction help? | [Frozen forecasts](../../stats/study_plots/study_plots_pairForecasts.png) | Ridge won on the 27 test pairs. The separate penalty comparison was small. |
| Which genes depart from addition? | [Partner example](../../stats/event_ranks/event_ranks_figuresMethod.png) · [16 methods](../../stats/event_ranks/event_ranks_figuresBenchmark.png) | Separate overall ranking from ranking genes within one double. |
| Are the same links present? | [Norman](../../stats/resid_links/resid_links_figuresNorman.png) · [Wessels](../../stats/resid_links/resid_links_figuresWessels.png) | Four links recur by descriptive criteria. Gold denotes evidence about related protein complexes. |
| Why can a network look consistent? | [Parent reuse](../../stats/noise_model/noise_model_figuresSubtraction.png) · [SVG](../../stats/noise_model/noise_model_figuresSubtraction.svg) | The median drops from 0.658 to 0.082 with separate parent measurements. |
| Does the correction improve reproducibility? | [Held-out scores](../../stats/noise_model/noise_model_figuresAccuracy.png) · [SVG](../../stats/noise_model/noise_model_figuresAccuracy.svg) | Error fell against crossed measurements. The simpler controls still led. |
| Which links changed? | [Wessels matrices](../../stats/noise_model/noise_model_figuresWessels.png) · [Norman graph](../../stats/noise_model/noise_model_figuresNorman.png) | The matched Wessels and original Norman panels are different. Compare estimates within each screen. |

The [four-figure notebook](../../books/noise_model/noise_model_networkMeasurementError.ipynb) regenerates the measurement study as editable SVG and 320-dpi PNG. The [project review](../../mkdwn/study_notes/study_notes_findings.md) maps each figure to its claim and limitations.

## Original atlas

The seven pages of the atlas use archived predictions and measured RNA. The first two pages show forecasts for the 27 held-out double activations. The remaining five pages compare measured RNA, PCA and scGPT on the same 105 whole-target holdouts. Each figure is also available as an editable SVG and a 400-dpi PNG. [Print-ready atlas](../../stats/study_plots/study_plots_figureAtlas.pdf) · [Run All notebook](../../books/study_plots/study_plots_normanPublicationFigures.ipynb) · [Source and export checksums](../../stats/study_plots/study_plots_manifest.json)

| Page | Figure and interpretation | Files |
| ---: | --- | --- |
| 1 | **Forecast performance.** Eight models ranked by test error, four development stability comparisons and the paired accuracy change when the penalty is added. | [PNG](../../stats/study_plots/study_plots_pairForecasts.png) · [SVG](../../stats/study_plots/study_plots_pairForecasts.svg) |
| 2 | **Joint behavior of the doubles.** Each tile counts gene pairs by their glycolytic and erythroid ranks. The signed values show all six relationships for measured RNA and the frozen penalized forecast. | [PNG](../../stats/study_plots/study_plots_pairRelationships.png) · [SVG](../../stats/study_plots/study_plots_pairRelationships.svg) |
| 3 | **Four programs, six edges.** Each node is a program. Solid lines indicate positive correlations, dashed lines negative correlations. Labels give exact correlations to three decimal places. All six edges are drawn in all three networks, including near-zero values. | [PNG](../../stats/study_plots/study_plots_representationNetworks.png) · [SVG](../../stats/study_plots/study_plots_representationNetworks.svg) |
| 4 | **G1/S replication.** The RNA halves have the lowest agreement of the four programs (ρ = 0.263). | [PNG](../../stats/study_plots/study_plots_g1sReplication.png) · [SVG](../../stats/study_plots/study_plots_g1sReplication.svg) |
| 5 | **MHC-I loading.** The measured IRF1 shift is much larger than either readout recovers. | [PNG](../../stats/study_plots/study_plots_mhciLoading.png) · [SVG](../../stats/study_plots/study_plots_mhciLoading.svg) |
| 6 | **Glycolytic enzymes.** Both readouts rank targets closely to RNA, while overstating the inverse association with MHC-I. | [PNG](../../stats/study_plots/study_plots_glycolyticEnzymes.png) · [SVG](../../stats/study_plots/study_plots_glycolyticEnzymes.svg) |
| 7 | **Erythroid output.** Both readouts recover a large positive IKZF3 shift. The scGPT estimate differs more from the measured magnitude. | [PNG](../../stats/study_plots/study_plots_erythroidOutput.png) · [SVG](../../stats/study_plots/study_plots_erythroidOutput.svg) |

**Reading a program page.** The five named targets occur at the minimum, first quartile, median, third quartile and maximum of that program’s measured shift. The same rule selects examples on all four pages. The heatmap shows how the program ranks targets together with each of the other three programs. On the cumulative error curve, the height at a given error is the fraction of all 105 targets with an absolute error at or below that value. RNA half agreement at the foot of each page uses distinct cells. Readout agreement uses the same cells for the measured and decoded scores. [Target-level shifts](../../stats/embed_scgpt/embed_scgpt_targetShifts.csv) · [All six correlations](../../stats/embed_scgpt/embed_scgpt_programRelationships.csv) · [Rank agreement and errors](../../stats/embed_scgpt/embed_scgpt_programMetrics.csv)

**Development sensitivity figure.** A supplementary chart shows how agreement with the predicted correction changes when the measured departure uses a disjoint half of the parent cells. It covers all four programs on the 104 development pairs. [Figure](../../stats/scope_check/scope_check_parentHalfResiduals.svg) · [Diagnostic and notebook](../../mkdwn/score_notes/score_notes_parentHalfResiduals.md)

[Course report](../first_draft/paper_manuscript_draft.md) · [Methods](suppl_notes_methods.md)
