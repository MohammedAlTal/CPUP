# Which program definitions carry useful information?

The common-outcome prediction evaluation and expanded native-panel runs are complete. Both include ridge, the ordinary and repeatability-penalized ensembles, raw addition and calibrated sum. The original 27 Norman pairs were evaluated once for this release after freezing all forecasts. [Common-target ranking](panel_plans_familyForecastResults.md) · [Panel counts and native gains](panel_plans_familyNativeResults.md) · [Protocol](panel_plans_familyModelProtocol.md)

The registry contains 753 Norman definitions across five families. Its historical screens flagged 193 as usable. Our earlier [745-set sensitivity analysis](../model_notes/model_notes_registrySensitivity.md) compared how two training procedures performed on each endpoint. A comparison of families requires a common task because changing a marker list also changes the quantity the model predicts.

| Family | Norman supplied / historically usable | What to check |
|---|---:|---|
| Manual | 51 / 40 | Record the cellular context, source, marker direction and unresolved gene assignments. |
| Hallmark | 50 / 22 | Examine overlapping genes and broad signatures. Lock database release and mapping. |
| CollecTRI | 632 / 115 | Preserve signed regulatory footprints where the source supplies direction. Compare signed scoring with the current grouped readout. |
| Control NMF | 10 / 10 | Fit on designated training controls. Match factors across folds by loadings and report stability over refits. |
| Co-response | 10 / 6 | Learn groups only from permitted single perturbations. Relearn without excluded parents in a target-transfer test. |

## Three outcomes for each family

- **Measurement:** eligible / supplied, retained marker count and coverage, split-half rank agreement, loss of agreement after omitting a marker. Show the full denominator with every family.
- **Biology:** evaluate agreement with an independently chosen marker subset or external pathway measurement for the same process. Forbid overlap between predictor and validation markers. Where no common endpoint is credible, report only the family’s internal measurement results.
- **Prediction:** construct features from the candidate family and predict the same held-out anchor response for every family. Give every model identical perturbation folds and number of available inputs or a matched complexity budget. Report standardized error relative to the calibrated-sum baseline. Report both the common-anchor subset and its coverage.

## Analysis and controls

Within each screen, match alternative sets or random genes on size, expression and detection. Include a version with markers shared between two tested programs removed. Use equal weight per family, then per biological process within family, to keep the large regulon collection from deciding the overall result. Estimate paired differences by resampling perturbation pairs and repeat after omitting all pairs containing each parent. Wessels results can also be checked across guide orders. Retain native units alongside normalized errors.

Keep the historical response-informed flag for provenance. Promotion in a prospective analysis uses controls, permitted single data, biological review and a frozen rule. For an expanded panel derived from responses, any nested training restriction applies to panel learning, feature preprocessing, model tuning and evaluation. Anticipated failure modes include unstable NMF factors, sparse negative TF footprints, co-response groups dominated by one parent and repeatedly counted markers. The final table should identify which of these explanations the data support, plus cases that remain unresolved.

[Planning index](../README.md) · [Registry family counts](../../stats/panel_atlas/panel_atlas_familyCounts.csv) · [MSigDB collections](https://www.gsea-msigdb.org/gsea/msigdb/collections.jsp) · [CollecTRI](https://academic.oup.com/nar/article/51/20/10934/7318114)
