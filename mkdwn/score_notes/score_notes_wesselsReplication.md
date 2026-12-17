# What carried over to THP-1 knockdowns?

**Correcting addition helped across both screens. Choosing an extra input by its correlation did not give a consistent gain.** The fixed ridge forecast reduced average standardized absolute error by 41.8% relative to addition in THP-1 cells. We learned the coefficients again from the Wessels training pairs. This tests whether the method works in another screen. It does not measure how accurately K562 coefficients transfer.

[Eight-figure review](../../stats/knock_plots/README.md) · [CPU Run All](../../books/bench_score/bench_score_replicationBenchmarks.ipynb) · [Analysis plan](../model_notes/model_notes_wesselsProtocol.md) · [Frozen pairs](../../stats/knock_fixed/knock_fixed_pairs.csv) · [Marker lists](../../stats/knock_fixed/knock_fixed_panels.json)

## What we measured

Each of 136 pairs had at least 30 cells in the double and each single. We kept all lanes and both array orientations of a pair together. Each of the 26,365 double cells contributed to one of the 136 measurements. We trained on four folds and tested on the remaining fold, rotating through five folds. The 26 supported single conditions define each program’s scale, including 24 parent targets. The four endpoints contribute equally to each pair’s error.

The two screens share exactly the four G1/S and nine glycolysis markers. In THP-1 the 15-gene phagocyte and 76-gene ribosomal signatures replace erythroid output and MHC-I loading. We chose these after reviewing singles, before fitting double outcomes. We did not use the registry's response pass flag. The supplied marker lists had already undergone upstream selection. This limits claims of fully independent endpoint discovery. See the [biological review](../panel_notes/panel_notes_wesselsLiterature.md).

The [source audit](../assay_notes/assay_notes_wesselsCounts.md) matched all 30,707 source cells against the original GEO matrices and reconciled both published RNA summary fields. We score 20,631 endogenous columns. The 142 S controls serve the singles and the 141 D controls serve the doubles. The other 141 controls form a disjoint reference sensitivity check. They provide no new pairs.

## Prediction and uncertainty

| Method | Mean standardized absolute error ↓ | What changed |
|---|---:|---|
| No change | 0.8708 | Zero response |
| Addition | 0.7066 | Sum of measured parent shifts |
| Calibrated addition | 0.4836 | A slope for the parent sum |
| Fixed ridge | 0.4111 | Sum, absolute difference and product |
| Ordinary blend | 0.4111 | Almost all weight went to ridge |
| Repeatability penalty | 0.4111 | All 20 weights on ridge were exactly one |
| Variable variance | 0.4128 | Cell sampling uncertainty changes observation weights |
| All four programs | 0.4015 | All twelve features, with nested penalty tuning |
| Strongest neighbor | 0.3988 | Own program and its strongest training association |
| Mean random loss | 0.4029 | Average loss over all 81 choices |
| Cell-resampling votes | 0.3978 | Weight the three neighboring predictions by selection frequency |
| Equal weights | 0.3921 | Average the three neighboring predictions |

Ridge won against addition on 124 of 136 pairs. Its mean error reduction was 0.2955, with a paired 95% range of 0.2479 to 0.3478. Against calibrated addition the gain was 0.0725, range 0.0512 to 0.0942. The ordinary blend already assigned full ridge weight in 19 of 20 fits and 0.999948 in the remaining fit. The penalty had almost no room to help. Equal weighting was numerically best. Its difference from all four programs was −0.0094, range −0.0202 to +0.0008.

The fixed model covered 89.9% of 544 outcomes with nominal 90% intervals. Variable variance narrowed the average width from 1.697 to 1.643 standardized units and covered 88.1%. Among the 59 pairs with fewer than 150 cells the variable model covered 84.3%. We retained the 250-cell planned depth used on Norman. [Coverage and width](../../stats/knock_score/knock_score_varianceSummary.csv) · [Depth assumptions](../../stats/knock_score/knock_score_variancePlannedDepth.csv)

[All methods](../../stats/knock_score/knock_score_metrics.csv) · [Paired differences](../../stats/knock_score/knock_score_comparisons.csv) · [Blend weights](../../stats/knock_score/knock_score_weights.csv) · [v1 predictions](../../stats/knock_score/knock_score_ensemble.csv) · [Network predictions](../../stats/knock_score/knock_score_predictions.csv)

## Relationships tell a different story

The two identical marker sets showed positive G1/S–glycolysis correlations in both screens, +0.354 over Norman doubles and +0.537 over Wessels doubles. Different targets, cell lines and perturbation technologies prevent attributing the difference to any one factor.

The strongest-neighbor rule had **0.0041 lower** error than random on Wessels, with a difference range of −0.0119 to +0.0036 for graph minus random. In Norman it had **0.0148 higher** error. For Wessels the sign reversed after withholding all training doubles involving one parent at a time. That comparison yielded 0.0070 higher error than random, range +0.0004 to +0.0138. Parent singles remained available.

On Wessels the graph rule reproduced the six correlations more closely than the all-program fit. Its average absolute correlation gap was 0.0644 versus 0.1268. A useful example is G1/S versus phagocyte RNA. The measured association was −0.541. The all-program model exaggerated it to −0.777. Across Norman pairs the all-program fit had the smallest correlation gap. Forecasting a program and preserving how programs vary together are distinct goals.

[Cross-screen error plots](../../stats/knock_plots/knock_plots_replication.png) · [All six edges per screen](../../stats/knock_plots/knock_plots_relationships.png) · [THP-1 network](../../stats/knock_plots/knock_plots_wesselsNetwork.png) · [Parent exclusions](../../stats/knock_score/knock_score_contrasts.csv) · [Correlation uncertainty](../../stats/knock_score/knock_score_edgeContrasts.csv)

## Sensitivity and independent checks

| Scoring choice | Addition | Fixed ridge | Graph minus random |
|---|---:|---:|---:|
| Primary | 0.7066 | 0.4111 | −0.0041 |
| Published library totals | 0.7066 | 0.4111 | −0.0041 |
| Exclude L1 | 0.7300 | 0.4126 | −0.0158 |
| Replace D with T controls | 0.6300 | 0.4097 | −0.0055 |

We kept the original pair set after omitting L1. The strongest-neighbor estimate depends on lane inclusion. The ridge advantage survived all three checks. Uncertainty ranges resample pairs 10,000 times with the fitted predictions fixed. Shared targets, control cells and overlapping training folds limit independence. The comparisons are descriptive and have no multiplicity correction.

Of 136 pairs, 86 had at least 30 cells per array orientation. With common D controls, rank agreement between orientations was 0.558 for G1/S, 0.571 for glycolysis, 0.809 for phagocyte and 0.704 for ribosomal RNA. These technical comparisons reuse the same screen. [Array support and shifts](../../stats/knock_score/knock_score_arrays.csv) · [Agreement](../../stats/knock_score/knock_score_arrayAgreement.csv)

## Reproduction

Run `PYTHONPATH=src python -m cdse_panel.wessels_replication_cli` with the project’s cohorts dependencies. The offline route verifies the frozen input hashes and refits from the [compressed marker extract](../../input/panel_thp1s/panel_thp1s_eligibleCells.csv.gz). Add `--from-source` to rebuild the extract from the original H5AD, registry and control split. [Source and split hashes](../../stats/knock_fixed/knock_fixed_manifest.json) · [Result hashes](../../stats/knock_score/knock_score_manifest.json) · [Fold integrity tests](../../tests/model_tests/model_tests_wesselsReplication.py) · [Simpler model controls](score_notes_replicationReview.md)
