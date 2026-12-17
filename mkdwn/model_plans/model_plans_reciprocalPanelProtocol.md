# Does the E2F + G2/M panel help across opposite Wessels guide orders?

## Primary comparison

Use the 86 THP-1 double knockdowns with at least 30 cells in each physical guide arrangement, their original five pair folds, seed 4500, and the 30 previously frozen hidden RNA scores. Use only Wessels development data. The two competing assays are the frozen E2F + G2/M and glycolysis + G1/S panels. Each has 13 genes, two scores (9 and 4 markers) and no markers in the hidden outputs. The choice of E2F + G2/M was prompted by the earlier development rotation. This study evaluates robustness on the same screen.

Fit parent-only, parent plus original and parent plus E2F + G2/M on exactly the same pairs, rows and RNA truth within each comparison. Use the prior standardized residual ridge and repeatability-penalized ensemble with identical nine parent features and nested training of the ensemble weights. Keep all measurements of an outer evaluation pair out of its training. Standardize program error by the frozen RMS single response with floor 0.05. As a sensitivity, allow both input arms the candidate's six parent features as well. Reproduce the earlier 86-pair original-panel and parent-only forecasts for every prior cell/reference assignment.

1. **Mixed guides.** Use the original disjoint cell halves and D-control halves. Both cell halves contain both physical guide arrangements. Evaluate both directions.
2. **Opposite guides.** Use the two complete physical guide orders of a pair as separate assay and truth populations. Predict order 2 from order 1 and reverse, using disjoint D controls. Repeat with the reference assignments exchanged. Refit for each orientation and assignment. Average equal-weight orientations and reference swaps within pair. The historical hidden outcome values are fixed within each registered view. The mixed and opposite-order views sample different cell populations.

## Fixed-truth and equal-depth sensitivity

Also reserve exactly the same hidden cells within each comparison of mixed and opposite assay designs. Take the frozen A or B half of the outcome guide order as truth. Use only the companion half for the measured panel. In each pair use a strictly opposite guide sample of 2k cells or a balanced sample of k cells per guide, where k is the smaller of half the available opposite-guide count (rounded down) and the available same-guide count. Use outcome-independent barcode priorities and nest the k opposite-guide cells inside the 2k. Keep both central panels and their D-control references matched. Repeat across both guide directions and both cell/reference assignments. These secondary scores retain the frozen 30 program definitions and are measured at lower depth than the original full-order outcomes. They isolate the change in input composition at fixed scoring cells and matched input cell count.

## Evaluation

The primary model is the ensemble. Compare mean standardized absolute error for each assay and parents alone. The direct within-design panel advantage is original-panel error minus E2F-panel error. The primary interaction is that advantage in mixed cells minus its value across opposite guides. A positive interaction indicates attenuation. Compute errors across the 30 hidden programs and orientations within each gene pair first. Obtain paired 95% intervals by resampling 86 whole pairs 4,000 times. Report both models, both physical directions, the six fixed hidden groups, the original mixed-guide reference, the fixed-truth sensitivity, and the candidate-parent control. Treat group and direction checks as descriptive. Do not treat guide or reference swaps as extra pairs. Joung remains excluded.

[Seven-assay rotation](model_plans_panelRotationResults.md) · [Original reciprocal-guide experiment](model_plans_crossPanelResults.md)
