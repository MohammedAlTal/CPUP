# What do the benchmark rankings mean?

**The most reproducible gain came from correcting the size of the additive forecast.** The strongest evidence for generalization is the second screen. The strongest evidence for a benchmark rank is the matched comparison to a published set of reference predictions. Those findings answer different questions.

[Open the eight figures offline](../../stats/knock_plots/README.md) · [Run All on CPU](../../books/bench_score/bench_score_replicationBenchmarks.ipynb) · [Project map](../README.md)

## Three levels of evidence

1. **Baseline on our own task.** A baseline is a prediction rule. We applied addition to our own four scores and 27 test pairs. Ridge reduced standardized MAE from 0.6871 to 0.5853. The 14.8% gain belongs to [that specific frozen evaluation](score_notes_v1Test.md). We used the stored results and left the original evaluation intact.
2. **Rank on a published task.** A benchmark specifies the data, split, preprocessing, output, evaluation and reference methods. We fit a separate ridge correction per gene on the [Ahlmann-Eltze et al. protocol](score_notes_publishedBenchmark.md). Mean L2 was 2.3923 versus 2.7658 for addition. That places our adaptation first among ten entries on this metric. We reproduced all 2,790 source scores and 808 reference curve coordinates. Pearson delta was effectively tied with addition. The 310 evaluations covered 122 distinct pairs. All had appeared in earlier project analyses. The rank is retrospective and limited to the paper’s roster.
3. **Comparison to reported results.** We replayed the [Azizi lab’s SHERLOCK split](score_notes_benchmarkEligibility.md). On 22 held-out pairs, gene-wise ridge reached pooled Pearson r of 0.8882, addition 0.8717, and five reported SHERLOCK runs averaged 0.8362. The reported run summaries permit a numerical comparison. We did not have SHERLOCK’s per-pair predictions. The two local forecasts can be compared pairwise. The shared gene filter uses all cells, as in the lab’s protocol.

The [Wessels study](score_notes_wesselsReplication.md) adds a separate test of the training procedure in THP-1 cells. The procedure learned new coefficients. A claim about transporting a model without retraining would require a different experiment.

## The simpler control matters

After seeing the profile benchmark results, we repeated the comparison with a single predictor. This control fits the residual using an intercept and the standardized parent sum with the original 0.1 ridge penalty. The full correction adds the absolute parent difference and product. V1’s calibrated addition instead fits a bounded slope through the origin. These controls ask different questions.

| Evaluation | Metric | Addition | Sum-only ridge | Three-feature ridge | Gain of three features over sum only, 95% range |
|---|---|---:|---:|---:|---:|
| Norman, 104 development pairs | Standardized MAE ↓ | 0.5236 | **0.4404** | 0.4526 | −0.0122 [−0.0248, −0.0006] |
| Wessels, 136 pairs | Standardized MAE ↓ | 0.7066 | 0.4193 | **0.4111** | +0.0082 [+0.00002, +0.0169] |
| Published Norman profiles | Mean L2 ↓ | 2.7658 | 2.4103 | **2.3923** | +0.0181 [−0.0131, +0.0500] |
| SHERLOCK split | Pooled Pearson r ↑ | 0.8717 | 0.8862 | **0.8882** | +0.0021 [−0.0015, +0.0062] |

Positive gain favors the three-feature correction. These post hoc comparisons use 10,000 paired resamples with fitted forecasts fixed. The five-split profile task groups repeated evaluations by unique pair. Overlapping parents and controls remain. The extra two features help inconsistently. Fitting the sum alone accounts for 95.2% of the L2 improvement over addition. The similarity across controls argues against attributing the full improvement to learned biological interactions.

[Control results](../../stats/knock_nulls/knock_nulls_controlScores.csv) · [Program losses](../../stats/knock_nulls/knock_nulls_pairLosses.csv) · [Profile controls](../../stats/bench_score/bench_score_diagnostics.csv) · [Profile contrasts](../../stats/bench_score/bench_score_contrasts.csv)

## Which interactions did we recover?

The published retrieval evaluation asks which individual gene responses deviate substantially from addition for a given pair. At 10% false discoveries, the gene-wise adaptation led nine methods with **1.40% recall**. At 20% it led with **5.62% recall**. The no-change reference led at 50%. These thresholds illustrate the published curve after inspection. High relative rank can coexist with low sensitivity.

The network diagrams instead show how pairs of RNA program scores vary across perturbations. Gold highlights directional evidence from related experiments. The [Norman](../panel_notes/panel_notes_networkLiterature.md) and [Wessels](../panel_notes/panel_notes_wesselsLiterature.md) reviews found no independent replication of our exact program correlations. The studies provide stronger evidence for specific target combinations, CBL + CNN1 and HDAC3 + KDM1A, which we show separately. An association between two scores cannot establish activation or inhibition.

## Figure guide

| Figure | What to look for |
|---|---|
| [Scorecard](../../stats/knock_plots/knock_plots_scorecard.png) | Local and published tasks have different units. |
| [Calibration](../../stats/knock_plots/knock_plots_calibration.png) | Distance improved on all five splits. Pearson delta improved on two. |
| [Interaction retrieval](../../stats/knock_plots/knock_plots_retrieval.png) | Recovery and rank depend on the false discovery proportion. |
| [Lab comparison](../../stats/knock_plots/knock_plots_sherlock.png) | Per-pair evidence is available only for the two local methods. |
| [Norman program network](../../stats/knock_plots/knock_plots_normanNetwork.png) | Two related K562 findings and a genetic interaction from the same study. |
| [Wessels program network](../../stats/knock_plots/knock_plots_wesselsNetwork.png) | Independent differentiation context and a target pair followed up by protein assays. |
| [Relationship heatmap](../../stats/knock_plots/knock_plots_relationships.png) | Which methods exaggerate or weaken each measured association. |
| [Cross-screen replication](../../stats/knock_plots/knock_plots_replication.png) | Which results persist after excluding training doubles involving one parent. |

All images also have editable SVG versions. Open the gallery locally, select a figure and use the download buttons. The notebook refits the local comparisons from verified inputs, reuses the published reference scores, and packages the results in a ZIP. It requires no GPU. The linked study notes explain how to repeat the larger archive checks separately.

## Reproduce from the project root

Use Python 3.11 or newer with the project’s cohorts dependencies. The replay uses the existing Norman summaries and does not unseal or rescore the original test.

```sh
PYTHONPATH=src python -m cdse_panel.wessels_replication_cli
PYTHONPATH=src python -m cdse_panel.benchmark_cli
PYTHONPATH=src python -m cdse_panel.benchmark_interactions
PYTHONPATH=src python -m cdse_panel.sherlock_cli
PYTHONPATH=src python -m cdse_panel.replication_diagnostics
PYTHONPATH=src python -m cdse_panel.replication_atlas
```

For the presentation, lead with the simpler control and prediction across two screens. Use the program networks to explain how a good average forecast can misrepresent biological relationships. For a paper, the next independent test should specify calibration-only and interaction controls before observing the new outcomes.
