# How Chunni's panels change the four upgrades

**The additions are mapped, with the Norman comparisons complete for the four primary programs.** The new panel families provide an exploratory sensitivity analysis. Wessels now provides a [second-screen evaluation](../score_notes/score_notes_wesselsReplication.md) and ComboSciPlex has a descriptive role. The [biological review](../panel_notes/panel_notes_biologicalScope.md) covers the proposed markers, signed associations, a possible RNA–PCA–scGPT network and a separate immune study.

**No full rerun is needed.** The frozen inputs and earlier result checksums passed review. Rescoring single and development double cells reproduced the original program shifts. The fixed-variance model reproduced the archived ridge forecasts. The 27 v1 test pairs have already been evaluated once. Any new claim of independent validation requires fresh evidence.

**For the presentation**, use the four frozen endpoints, illustrate an observed double with [DUSP9 + SNAI1](../../stats/noise_score/noise_score_example.png), then show [why overall coverage hides large misses](../../stats/noise_score/noise_score_calibration.png). Keep the [six-edge comparison](../embed_notes/embed_notes_edgeStability.md) as a separate question about how well representations preserve RNA relationships.

## What we learned and what to do next

| Upgrade | Completed in this review | Next decision |
|---|---|---|
| Training and prediction | Same-half training gave lower error than opposite-half training. Twelve full-parent features improved four of six relationship estimates relative to three tuned features. With three fixed features, variable variance changed MAE from 0.4526 to 0.4519 and 90% coverage from 89.9% to 88.7%. | Keep ordinary ridge as the reference. Both interval models missed roughly a quarter of low-count outcomes. Test a prespecified sampling plan on fresh data. On THP-1, twelve inputs reduced MAE by 0.0061 relative to three, with a range spanning zero. [Training](../score_notes/score_notes_parentHalfTraining.md) · [Uncertainty](../score_notes/score_notes_varianceResults.md) |
| Panel scale | Screened all 753 Norman lists on S controls and singles. Repeated the fixed forecast comparison for the 745 scorable definitions. Both six-marker proposals ranked targets less repeatably than their broader manual counterparts. | Keep the four primary slide endpoints, including the flagged MHC-I readout. Use broader G2/M and ER stress-associated RNA as secondary candidates. Check phase overlap and marker directions before promoting either. [Screen](../panel_notes/panel_notes_manualScreen.md) · [Family forecasts](../model_notes/model_notes_registrySensitivity.md) |
| Relationships and feature learning | Re-estimated all six single-target associations with paired uncertainty, cross-half RNA and partial ranks. G1/S with glycolysis remained positive in all three estimates. G1/S with MHC-I weakened after adjustment. | The [marker removal comparison](../embed_notes/embed_notes_maskingResults.md) is complete. Both methods retained target information and lost some rank accuracy relative to matched masks. Check broader ridge grids and comparable dimensions for a future representation comparison. The [training-only graph comparison](../score_notes/score_notes_graphResults.md) found that using all programs gave lower error than choosing the strongest neighbor. Equal weighting also outperformed weighting by cell-resampling votes. These edges measure co-response. [Results](../embed_notes/embed_notes_edgeStability.md) · [Masking design](../embed_notes/embed_notes_edgeAndFeatureValidation.md) |
| External evidence | Wessels has 136 supported pairs across 24 parents. Screened 96 THP-1 definitions on singles and S controls. ComboSciPlex has seven complete drug pairs by name. | The [GEO count audit](../assay_notes/assay_notes_wesselsCounts.md), [split](../model_notes/model_notes_wesselsProtocol.md) and [Wessels fits](../score_notes/score_notes_wesselsReplication.md) are complete. Keep Pacalin for a narrower K562 singles transfer question. Use ComboSciPlex for well-level descriptive checks. [Cohort audit](../assay_notes/assay_notes_cohortPreflight.md) · [Wessels pilot](../assay_notes/assay_notes_wesselsSingles.md) · [Primary studies](../assay_notes/assay_notes_screenEvidence.md) |

## How to use the registry

The supplied flag marks **540 of 2,359** sets across three screens. Its validation includes perturbation responses and agreement between groups of genes over conditions that appear to include doubles. It is useful for triage. The forecasting comparison instead derives eligibility from single-reference controls and reports all scorable sets. Some supplied memberships were already learned or filtered using broader control sets. The expanded results are exploratory. The same cells, markers and pairs recur across many definitions.

| Family | Role | What needs checking |
|---|---|---|
| A · Manual | Biological interpretation and candidate slide panels | Ask for gene-level references, expected direction and rationale for each flagged member. Eight of the 40 passing Norman manual lists carry additional gene warnings. |
| B · Hallmark | Broad curated comparison with all 50 sets retained for review | Record the GMT release and filtered membership. Large overlapping sets can be more stable simply by averaging more genes. [MSigDB collection](https://www.gsea-msigdb.org/gsea/msigdb/human/collection_details.jsp) |
| C · CollecTRI | Separate positive- and negative-target summaries | Check signs, aliases, expressed TFs and overlap. Only six Norman TFs retain both directions among the flagged-as-usable sets. An average over one direction is a target RNA summary. [CollecTRI](https://pubmed.ncbi.nlm.nih.gov/37843125/) |
| D · NMF | Compare data-derived programs against curated biology | Refit with designated S controls, multiple initializations and stability checks. Chunni reports one rank-10 fit and incomplete convergence for Wessels. [Consensus NMF](https://pmc.ncbi.nlm.nih.gov/articles/PMC6639075/) |
| E · Co-response | Exploratory discovery from measured singles | Learning clusters on all singles can be permissible when those measurements are available to a double forecast. A held-out-single experiment must rebuild the clusters inside training. Remove technical features before clustering. Two flagged Wessels sets contain construct identifiers. |

## Provenance and follow-up review

The independent review is complete for the primary interpretation and candidate shortlist. Additional source material would allow a full reconstruction of the supplied flags. These items can proceed separately from the presentation.

1. Archive the original validation code, condition lists, gene-level audit and Hallmark and CollecTRI releases if available. Keep response-filtered flags out of primary outcome selection.
2. Retain the MHC-I warning and its B2M omission check. Document marker directions and overlap for secondary G2/M and ER stress readouts. For a new sensitivity analysis, vary one measurement choice at a time using the [planned checks](../model_notes/model_notes_forecastExpansion.md).
3. For THP-1, the [biological review](../panel_notes/panel_notes_biologicalScope.md) prioritizes myeloid and lysosomal RNA and G1/S for consideration. Check RNA library denominators and engineered features before freezing a Wessels split. Evaluate the doubles only after recording the endpoints and design.
4. The [marker experiment](../embed_notes/embed_notes_maskingDesign.md) preserved the RNA reference and target folds. All 25 outer PCA fits chose the lowest ridge penalty and all 25 scGPT fits chose the highest. A wider shared grid is a useful sensitivity check before attributing differences to the encoder.

## Reproduction order

The [masking notebook](../../books/genes_masks/genes_masks_normanMasking.ipynb) includes a CPU review and a GPU rerun. For the corresponding CLI, install the `scgpt` extra and run `cpup-masking`. The [variance notebook](../../books/noise_score/noise_score_normanVariance.ipynb) rebuilds the cell resamples, interval models and figures on CPU. The [training notebook](../../books/assay_split/assay_split_parentHalfTraining.ipynb) includes the complete primary and secondary four-program comparisons. The larger registry and cohort audits use the original local inputs. Keep the incoming HTML, CSV and H5AD files at the paths listed in the screen notes. To reproduce the extended review from the project root, install `python -m pip install -e '.[cohorts]'` and run the commands below. For the optional GEO metadata concordance check, use the additional argument in the [cohort audit](../assay_notes/assay_notes_cohortPreflight.md).

```sh
cpup-cohort-audit
cpup-parent-half-training
cpup-variance-measurements
cpup-variance-model
cpup-panel-registry
cpup-registry-forecasts
cpup-edge-stability
cpup-wessels-singles
```

[Project map](../README.md) · [Original upgrade rationale](study_notes_findings.md)
