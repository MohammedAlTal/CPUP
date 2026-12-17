# Which external scores can we compare?

**On the lab’s 22 held-out Norman pairs, our gene-wise correction reached pooled Pearson r = 0.8882.** Addition reached 0.8717. The five SHERLOCK runs in the [lab’s executed Norman notebook](https://github.com/azizilab/SHERLOCK_Reproducibility/blob/c8c7a3b05c6757a3398c29ceac8918d37afbec02/scripts/norman/1_norman_analysis.ipynb) averaged 0.8362. This is a retrospective comparison with reported scores on one shared split. The rank applies only to the three entries below.

| Rank | Method | Pooled Pearson r ↑ | Evidence |
|---:|---|---:|---|
| 1 | CPUP gene-wise ridge | 0.888216 | Refit on the other 109 doubles, using the fixed penalty of 0.1 |
| 2 | Addition | 0.871746 | Sum of the two measured single-gene effects |
| 3 | SHERLOCK | 0.836234 | Mean of five reported runs, range 0.828695–0.840743 |

The [tutorial](https://azizilabsherlock.readthedocs.io/en/latest/tutorials/combinatorial_perturbations.html) shows a single rounded result of **0.829**. It is consistent with run 1 and contributes no extra run. We read the manuscript notebook’s saved `ate_held` table. The [lab’s release notes](https://github.com/azizilab/SHERLOCK_Reproducibility/blob/c8c7a3b05c6757a3398c29ceac8918d37afbec02/results/README.md) describe the unavailable model artifacts. We did not retrain SHERLOCK or independently rescore its predictions. A paired uncertainty estimate against SHERLOCK would require its prediction matrix.

## What matched

- We used the [lab’s processed count matrix](https://github.com/azizilab/SHERLOCK/blob/0579300fba51b2a2a6189820489a5ddb04408e5f/datasets/_datasets.py), with 111,255 cells, 105 singles and 131 doubles. The [88 annotations](https://github.com/azizilab/SHERLOCK/blob/0579300fba51b2a2a6189820489a5ddb04408e5f/docs/tutorials/data/norman_genetic_interactions.csv) reproduce the original Python seed 42 sample after sorting each pair’s gene names. We took 20% rounded up within each of the eight strata in the CSV. All 22 selected pairs occur in the matrix. They account for 6,629 cells and leave 104,626 training cells.
- The lab selects genes with mean counts above 0.5 over **all cells** and adds perturbation targets. This provides 3,270 genes. We preserved that use of held-out cells for feature selection to match the published task. After filtering, the [lab’s transformation](https://github.com/azizilab/SHERLOCK/blob/0579300fba51b2a2a6189820489a5ddb04408e5f/preprocessing/_simple.py) scales each cell to 10,000 counts, takes log₂(1 + x), averages by condition and subtracts the pooled control mean. This differs from the lane-matched program score in CPUP v1.
- We fit [the same fixed ridge correction](../../codes/bench_score/bench_score_benchmarkGeneRidge.py) separately to each gene. We compute a single correlation after flattening all **71,940 gene-by-pair entries**. The [Ahlmann-Eltze replay](score_notes_publishedBenchmark.md) uses different splits, genes and aggregation. Those Pearson values belong on a separate scale.

Ridge exceeded addition by **0.01647**. A descriptive paired 95% range was +0.00403 to +0.02972 from 10,000 resamples of the 22 pairs, keeping all genes per pair and predictions fixed. Omitting one pair at a time gave +0.01312 to +0.01993. Separately, ridge beat addition on within-pair correlation for 17 of 22 pairs. Shared parents and controls limit independence. The [earlier CPUP split](../../stats/pairs_split/pairs_split_pairs.csv) includes 19 of these names in development and three in test. No earlier CPUP response labels enter these fits. This comparison cannot establish generalization to a new screen.

## Why TxPert is outside this ranking

[TxPert Fig. 3b](https://doi.org/10.1038/s41587-026-03113-4) uses a distinct Norman cohort and Pearson delta. The [public code](https://github.com/valence-labs/TxPert/tree/08d82eea86746b044cf7531f4ec8c5f60e1cb73f) and [Zenodo demo](https://doi.org/10.5281/zenodo.15420279) cover single-cell-line and cross-cell-line experiments. We could not verify the exact Norman double assignments, gene universe and corresponding prediction rows for Fig. 3b from those releases. Approximating the figure or using another split would not give a matched rank.

## Reproduce

Run `PYTHONPATH=src python -m cdse_panel.sherlock_cli` offline. Add `--from-archive` to retrieve the checksum-pinned original inputs, including the 1.7 GB matrix, using the project’s `cohorts` dependencies. The offline replay reproduced all eight files byte for byte. Independent augmented least squares agreed with every ridge prediction within 3.1 × 10⁻¹⁵. Replacing all held-out profiles after the common filter left both local forecasts unchanged.

[Scores](../../stats/bench_sherl/bench_sherl_scores.csv) · [Lab runs](../../stats/bench_sherl/bench_sherl_reportedRuns.csv) · [Split](../../stats/bench_sherl/bench_sherl_split.csv) · [Local pair diagnostics](../../stats/bench_sherl/bench_sherl_pairDiagnostics.csv) · [Hashes and paired contrast](../../stats/bench_sherl/bench_sherl_manifest.json)
