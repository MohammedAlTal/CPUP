# A shallow tree for program departures

## Question

Can a small nonlinear correction improve on the calibrated sum when predicting a double activation from the two measured singles? Compare all 104 Norman development pairs on their five existing folds. Keep the 32 primary RNA programs and the seven sensitivity programs separate. Use the archived normalized measurements, roles, folds and control definitions. The historical 27-pair test and Joung outcomes are outside this study. [Frozen endpoints](../../stats/panel_fixed/panel_fixed_endpoints.csv) · [Original error and event definitions](model_plans_normanErrorDirections.md)

## Model fixed before this fit

1. For each program, fit the existing calibrated sum on the available training pairs. It predicts the double from the sum of the two single effects, with an intercept and a ridge penalty of 0.1 on the standardized slope of the correction.
2. Fit one regression tree per program to the remaining training residuals, **observed double minus fitted calibrated sum**. Its two inputs are the signed sum of the parents and their absolute difference, in the same frozen program units. For instance, parents +1 and −1 have the same sum as two zero parents, but a gap of 2 rather than 0. Each leaf adds its mean training residual to the calibrated forecast.
3. Permit a maximum depth of one or two, at least 12 training pairs per leaf and squared-error splits. Fix the random seed at 4480. Depth one allows at most two leaf corrections, depth two at most four. Keep the fitted tree contribution at its full value. [Regression tree definition](https://scikit-learn.org/stable/modules/generated/sklearn.tree.DecisionTreeRegressor.html)
4. In each outer rotation, choose one common maximum depth using only the four outer-training folds. Hold out each of those four folds in turn and refit both the calibration and the tree on the other three. Choose the depth with the lower pooled inner mean absolute error on the 32 primary programs, giving pairs equal weight. A tie within 10⁻¹² goes to depth one. Refit on the four outer-training folds and predict the fifth. Apply the same depth choice to the sensitivity programs.

## Comparison

- **Overall error.** Average absolute errors across primary programs within a pair, then give each of the 104 pairs equal weight. Report the tree-minus-calibrated difference and a 95% percentile interval from 10,000 paired, whole-pair bootstrap draws (seed 4480). This measures variation in fixed development predictions. Repeated parents and shared training folds limit the independence of the pairs. Show raw addition as a reference.
- **Recovery of large departures.** Use the previously defined program- and fold-specific 90th percentile of the absolute observed departure from raw addition, calculated on the four outer-training folds. A held-out observation or forecast is large if its signed departure from raw addition strictly exceeds the cutoff in magnitude. Count correct calls, false calls and missed events separately above and below addition. Report precision and recall, with undefined precision for zero calls. Event counts describe pair–program measurements, whose programs can share markers.
- **Interpretation.** The model can trade average accuracy for event recovery. Assess both outcomes, including whether any extra correct calls come with additional false calls. A tree split describes a predictive pattern in RNA scores. Establishing the biological process behind that pattern requires separate evidence.

The team has previously examined these development outcomes and their error groups. This document freezes the specification of the new model on that existing development set. [Broader nonlinearity plan](model_plans_nonlinearity.md)
