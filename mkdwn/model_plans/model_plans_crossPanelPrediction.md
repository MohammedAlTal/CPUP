# Can one observed panel improve a forecast for another?

The measured-panel ridge and ensemble and the signed graph comparison are complete in both screens. The rotation tested the original assay and six alternatives, including rank-one versus unrestricted measured-score slopes. Broader low-rank models coupling the complete response remain open. [Rotation results](model_plans_panelRotationResults.md) [Separate-cell accuracy](model_plans_crossPanelResults.md) · [Learned and rewired graph results](model_plans_crossPanelGraphResults.md) · [Multi-network status](model_plans_crossPanelNetworkMap.md)

![Proposed model with a measured central panel and hidden metabolic and stress responses](../model_plots/model_plots_crossPanelDesign.png)

The center and outer panels illustrate a measurement design. Changes in arrow thickness represent hypothetical predictive contributions. An observed expression shift in central markers provides additional information about a combination that has already been assayed. Forecasting a completely unmeasured double has a different input budget.

## Two experiments

| Task | Features available for a new double | Target | Comparator |
|---|---|---|---|
| Predict an unmeasured combination | Responses to its two singles across the permitted panels | Vector of double shifts or departures | Calibrated sum, independent ridge, reduced-rank regression using identical inputs |
| Predict an unmeasured panel from an assayed combination | Same singles and the central panel’s measured double response | Outer panels’ hidden double shifts or departures | Same model trained without the central observation, plus a no-graph model that receives it |

Fix which genes and programs can enter each input. Mask shared markers between central and hidden readouts. In the second task, estimate the center-panel score on one set of double cells and the outer truth on a disjoint set with separate controls where feasible. Reverse roles, report reduced-depth sensitivity, and keep all views of a pair in its outer fold. This tests whether information follows the biological condition across measurements.

## Model and ablations

1. Predict all outer programs together from symmetric single-response features. Fit independent ridge and a reduced-rank regression with a shared output subspace. With identical features, row weights and regularization, unconstrained multi-output ridge gives the same slopes as fitting the outputs independently. Tune rank and shrinkage within training. Include an equal-weight blend as a strong historical development control.
2. Estimate signed residual correlations within training folds, crossing independent cell views when possible. Shrink weak or unstable edges. Compare a signed graph penalty that encourages compatible regression coefficients on related outputs with a penalty using only the shared low-rank structure.
3. Compare with no edges, degree- and sign-matched rewired edges, and a freely connected model with the same input budget. For the observed-center experiment, remove one input group at a time and estimate its incremental held-out value. Near-zero or unstable coefficients may be shown as absent.
4. Add 32-coordinate PCA or frozen scGPT features from parent singles in a separate ablation. Fit projections, readouts and feature selection on permitted training cells. Include marker-masked and matched random-removal controls. The existing embedding readout evaluates a related measurement task. [RNA and scGPT study](../embed_notes/embed_notes_scgptResults.md)

## Success measures and figure design

Report held-out standardized program error, directional event recovery, and mean absolute error in program correlations. Also compare link signs and the rankings of link strengths. Estimate intervals with pair-level sampling; include sensitivity to parent reuse and independent assay views. A zero-edge graph can perform well when the technical reference is noisy. Compare historical controls on the same data and metrics.

Build an overview network with labeled biological groups. Use a fixed layout across measured and predicted versions. Encode sign and strength in the legend, indicate missing or unstable links explicitly and show the full evaluated edge table. A second figure shows how much the measured center adds to held-out prediction for each outer group. A directed predictive coefficient and a directed biochemical effect require different supporting evidence. In the slide-4 style evidence overlay, each highlighted link should identify the cited experiment, endpoint and species.

Graph-guided regression and perturbation networks have published precedents. The proposed contribution is testing whether cross-measurement reliability weights improve the forecast of hidden processes with a fixed assay budget. [Earlier network results](../score_notes/score_notes_measurementError.md) · [Kim, Sohn and Xing](https://doi.org/10.1093/bioinformatics/btp218) · [D-SPIN](https://doi.org/10.1016/j.cell.2026.04.028) · [Planning index](../README.md)
