# Which biological processes show repeatable departures?

A prediction error and a program’s departure from addition answer different questions. A large observed departure can occur in a panel our model predicts poorly. Publish two rankings, one for the biology measured in doubles and one for prediction on held-out combinations.

## Observed ranking

For each pair and program compute the measured double minus the chosen additive reference. Keep the sign and the native units. Estimate the noise range from separately sampled cells and independent parent controls. In Wessels, repeat the measurement across guide orders where both have adequate coverage.

Report eligible pairs, the fraction exceeding a prespecified effect margin in each direction, the median magnitude among exceedances, uncertainty, and sensitivity to marker list and null scale. Choose program-specific equivalence margins before examining double outcomes, using single-response repeatability and a biologically meaningful minimum change. Classify a process as approximately additive only when uncertainty falls within the margin for the stated estimand. Use “inconclusive” when sparse data permit both small and important effects. Normalize by a training-only scale for cross-program comparisons and retain native units for interpretation.

## Predicted ranking

Use cross-fitted predictions and training-defined thresholds. Rank pair–program events by predicted residual magnitude and direction. Compare sum-only calibration, independent ridge, the existing partner-history predictor when its inputs are permitted, and the joint model. Report average precision, precision at a fixed list size, event prevalence, recall for each sign and within-pair average precision where positives exist. Give the denominator for every summary.

## Support for a biological claim

Identify the perturbation parents and markers driving a top-ranked program. Test rankings with shared markers removed, omit all pairs involving each parent in turn, and compare with expression- and size-matched genes. Adjust for the family of comparisons used to nominate processes. Reserve independent biological evidence for examples chosen on development data. If one parent or a change in cell-state composition explains a signal, document it.

The measured Norman ranking covers all 32 primary programs and all 192 scale-persistent nominations. The subsequent event experiment forecasts training-defined departures in all 32 programs on held-out pairs separately in Norman and Wessels. The stricter two-scale measured nominations and the single-scale forecasting labels have different denominators. Separate-cell checks tested signed repeatability and agreement with operational RNA tolerances. External functional equivalence and biological nomination against matched marker sets remain open. [Observed ranking](model_plans_normanProgramRepeatability.md) · [Held-out predictions](model_plans_programEventForecasts.md) · [Network comparisons](model_plans_normanProgramNetworks.md)

[Planning index](../README.md) · [Gene-level retrieval baseline](../score_notes/score_notes_interactionRetrieval.md) · [Eight-program network study](../score_notes/score_notes_residualNetworks.md)
