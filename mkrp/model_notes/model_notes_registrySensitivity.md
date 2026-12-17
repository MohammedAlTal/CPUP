# Does the half-training result depend on the panel definition?

**Same-half training had lower error for 41 of 51 manual sets and 34 of 50 Hallmark sets.** It also led on a majority of the CollecTRI and control NMF sets. Co-response sets split evenly. The especially large number of TF sets gives that family disproportionate influence over a pooled tally.

![Lower-error training method for each family of Norman program definitions](../../stats/atlas_score/atlas_score_familyErrors.png)

| Family | Scored | Same lower | Opposite lower | Median same − opposite MAE |
|---|---:|---:|---:|---:|
| Manual | 51 | 41 | 10 | −0.01234 |
| Hallmark | 50 | 34 | 16 | −0.00439 |
| CollecTRI | 624 | 567 | 57 | −0.03628 |
| Control NMF | 10 | 8 | 2 | −0.00488 |
| Co-response | 10 | 5 | 5 | −0.00001 |

The contrast subtracts the two mean errors **within each panel** before taking the median. This ordering matters. For example, the two separate manual-family medians slightly favor the opposite arm even though most individual panels favor the same arm. A fresh extraction of the raw matrix reproduced the signed outcomes and errors for all four reference models within 3.1 × 10⁻¹⁴. [Family estimates](../../stats/atlas_score/atlas_score_familyErrors.csv) · [All 745 panels](../../stats/atlas_score/atlas_score_programErrors.csv) · [Editable figure](../../stats/atlas_score/atlas_score_familyErrors.svg)

## Design and limits

This exploratory extension follows the four-program comparison. Use all supplied Norman sets that retain at least four unique expressed, non-target genes in the project's S controls. Include both positive and negative target sets as separate RNA summaries. The sign in a regulon name records the source annotation. Higher mean target RNA has the same numerical sign for both groups. A regulon score alone cannot establish TF activity.

Use the same 104 development doubles, D controls, ten S and parent splits, five held-out folds, three features and λ = 0.1 throughout. Compute the RMS of each set's scores across the 105 singles and floor it at 0.05 as in v1. Report each program's observed-double error under addition, full-parent ridge, same-half training and opposite-half training. Verify agreement with the four signed programs before summarizing. Report the median paired error difference and count favoring each method **within each family**. Never choose panels by forecast error or the supplied condition-wide validation flags.

Treat this as a sensitivity analysis. Marker overlap, common cells and shared pairs make programs dependent. NMF used the larger control population and co-response clusters used these same single interventions. Some manual definitions still need review. Only the four signed programs determine the primary comparison. [Protocol](model_notes_halfTrainingProtocol.md)

After the [registry screen](../panel_notes/panel_notes_manualScreen.md) and [primary training run](../score_notes/score_notes_parentHalfTraining.md), run `PYTHONPATH=src python -m cdse_panel.registry_forecast_cli` using the local registry and the project SciPy dependencies. The command rebuilds the gene shifts from GSE133344 and checks the selected controls, pair assignments, panel sizes and four original endpoints. [Run receipt](../../stats/atlas_score/atlas_score_manifest.json)
