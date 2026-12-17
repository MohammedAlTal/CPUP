# Which departures from addition are predictable?

Josh’s proposed ablation asks whether unequal single effects or a product term explains more than simple calibration. The feature comparison on the frozen common programs is complete. The retrospective error analysis with a disjoint-cell check is also complete. The [shallow-tree comparison](model_plans_normanShallowTree.md) is complete. The [comparison of linear-CPM and log2 addition](model_plans_normanAdditionScales.md) completes the fourth Norman development check. The earlier published Norman profile replay found that a sum-only correction explained 95.2% of the three-feature model’s gain in mean gene-profile distance. That percentage refers to a separate gene-wise evaluation. [Program-level results](model_plans_normanFeatureAblation.md) · [Benchmark controls](../score_notes/score_notes_replicationReview.md)

## Feature study on common folds

Use the same 104 development doubles, five frozen pair folds, control pools and eligible manual program definitions for every candidate. Begin with uncalibrated addition. For the four nested regressions, predict the residual from the parent sum, adding the absolute difference, the product, or both. Standardize features within training folds, retain an intercept, use identical regularization conventions and compute out-of-fold predictions for each pair. The unit of comparison is a pair. Panels are correlated endpoints.

| Candidate | Features or rule | Comparison it enables |
|---|---|---|
| Addition | Sum of measured single responses | Starting error |
| Calibrated sum | Sum with intercept and learned slope | Systematic size and offset correction |
| Sum + difference | Add absolute difference | Incremental value of unequal responses |
| Sum + product | Add product of signed shifts | Incremental value of joint magnitude and sign |
| Full ridge | All three | Whether both extra terms help together |
| Shallow nonlinear fit | One prespecified low-complexity curve or a depth-limited tree | Curvature and saturation beyond the feature models |

For example, restrict a tree to depths one and two with a minimum leaf size fixed in advance; select among these using inner development folds. Refit feature preprocessing inside each fold. A nonlinear model can be less accurate overall and still recover a few important large events. Report both outcomes, with an additive and a calibrated baseline.

## Test two null scales

[Completed scale comparison and named persistent events](model_plans_normanAdditionScales.md)

![Expected double RNA under two reference scales for the same singles](../model_plots/model_plots_additiveScales.png)

For a marker with control expression C and single expression levels A and B, linear CPM addition predicts A + B − C. Addition on the log scale is approximately A × B / C on the CPM scale. The illustration uses positive values without a pseudocount. In the analysis use the frozen offset for log scoring, handle undefined or negative predictions transparently, and predeclare a boundary sensitivity check. Compute the null per marker, then aggregate to the program with the same markers and weights. A nonlinear transform of a mean program score can give a different result.

Compare the two forecasts against identical observed double outcomes in native units and on a common reporting scale. Record the number of below-zero linear extrapolations. An apparent benefit of a nonlinear fit that disappears after changing the null scale has a different interpretation from one that reproduces under both.

## Error strata and decision

[Completed analysis and labeled figure](model_plans_normanErrorDirections.md)

Cross parent direction (same, opposite, near zero) with the sign and size of the measured departure. Derive the near-zero threshold and event cutoff from training data or measurement error. Bins defined by an observed double are for retrospective diagnosis. Use independent cell halves for event selection and measurement where possible. Show denominators, out-of-fold error and signed-event precision and recall. Summarize all outputs with paired differences and leave-parent-out sensitivity.

Freeze the winning rule, feature budget, endpoint and eligibility before external evaluation. Report the previously used 27 pairs once as a historical score for that rule if useful. The first prospective comparison should use a separately eligible cohort. [Joung metadata audit](../extra_notes/extra_notes_joungAudit.md) · [Ranking biological processes](model_plans_processRanking.md) · [Planning index](../README.md)
