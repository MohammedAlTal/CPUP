# Where multi-network prediction stands

We have measured-panel forecasts within **two** perturbation screens. We can reveal two RNA scores in a double and jointly estimate a vector of 30 hidden responses across six biological groups. The maps use the same node colors in both screens and arrange connected programs together. Measuring the central panel helped. Giving the model a graph of hidden-program relationships added no reliable forecasting gain over both controls. [Measured-panel result](model_plans_crossPanelResults.md) · [Graph comparison](model_plans_crossPanelGraphResults.md)

## Norman · K562 activation

![Norman network of measured-score contributions and signed hidden-program associations](../../stats/graph_check/graph_check_figuresNormanProgramGraph.png)

## Wessels · THP-1 knockdown

![Wessels network of measured-score contributions and signed hidden-program associations](../../stats/graph_check/graph_check_figuresWesselsProgramGraph.png)

**How to read the maps.** In the upper strip, each diamond is a measured RNA score. Its two branches identify the hidden programs with the greatest selected reduction in held-out ridge error when the other measured score was already available. The middle strip shows the same 14 selected training associations per screen as the original maps. Each connected set of programs has its own space. Solid teal edges indicate positive cross-half RNA associations and dashed red edges indicate negative associations. Thicker, darker edges indicate larger absolute weights. Circle color identifies biological group. The bottom strip lists the remaining modeled programs, so all 30 hidden outcomes are represented. A program can appear in both the measured-score and training strips. These relationships describe prediction or covariance and would need independent support for a molecular mechanism. [Full-size Norman SVG](../../stats/graph_check/graph_check_figuresNormanProgramGraph.svg) · [Full-size Wessels SVG](../../stats/graph_check/graph_check_figuresWesselsProgramGraph.svg) · [Hidden link table](../../stats/graph_check/graph_check_graphConsensus.csv) · [Measured-score ablations](../../stats/panel_score/panel_score_conditionalLinks.csv)

## From the slide 16 concept to a testable model

| Part of the concept | What we can say |
|---|---|
| Measure one panel and predict other processes | Completed for one fixed panel, glycolysis plus G1/S. It improved predictions across separate cells in both screens. Under opposite physical guide orders in Wessels its advantage was smaller and uncertain. |
| Use links between hidden programs | Tested using signed associations, with 20 matched rewired controls. The links often recurred on held-out RNA, but coupling the measured-score weights gave little forecasting benefit. |
| Rotate which panel is measured | Completed. Seven disjoint 13-marker assays were alternately observed, predicting the same 30 hidden scores in both screens. The E2F + G2/M panel was consistently selected in Wessels. Norman retained several plausible panels. [Heatmap and forecast results](model_plans_panelRotationResults.md) |
| Transfer a model fitted in one screen to the other | Tested in both directions on the same 30 hidden scores. With each screen scaled by its singles, the original panel improved over parent-only transfer in both directions. Destination-trained models had lower error. [Transfer heatmap and scaling sensitivity](model_plans_crossScreenTransferResults.md) |
| Identify reciprocal biological effects between programs | Open. Changing the measured panel establishes predictive relationships. Testing whether one process drives another requires further interventions. |

**Guide replication.** On 86 matched Wessels pairs, E2F + G2/M outperformed the original panel under both mixed and reciprocal guide arrays, with a smaller advantage across arrays. Both panels used the same hidden RNA and inputs of equal depth in a separate sensitivity analysis. [Reciprocal-guide result](model_plans_reciprocalPanelResults.md) · [Broader model design](model_plans_crossPanelPrediction.md) · [Network figure style](../usage_notes/usage_notes_networkFigures.md)
