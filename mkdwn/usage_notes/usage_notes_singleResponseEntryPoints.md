# Running the single-response measurements

From the project root, the CLI verifies the frozen inputs and regenerates eight tables, five figures in PNG and SVG, and a checksum manifest. The default inputs are in `data/program-panels/k562-review-v1/`. Results go to `results/single_responses/`. [Panel decision](../panel_notes/panel_notes_panelDecision.md) · [Results and figures](../panel_notes/panel_notes_singleResponseResults.md)

```sh
PYTHONPATH=src python3 -m cdse_panel.single_response_cli
```

An editable installation exposes the command `cpup-single-responses`. Both forms accept `--input-dir` and `--output-dir`. The manifest records the hash of the **decompressed** counts CSV so that compressing the same scientific input with a different gzip encoder preserves its identity. It also records the frozen panel hash, evidence hash, split seeds, package versions and output digests. [Run manifest](../../stats/genes_shift/genes_shift_manifest.json)

For a standalone run, choose **Run all** in the measurement notebook. It reuses the compact reviewed data when available and can reconstruct those inputs from the public GEO release. It displays the repeatability table and five figures. Optional overrides are `CDSE_REVIEW_DIR` for the compact data, `CDSE_DATA_DIR` for the raw GEO cache and `CDSE_RESULTS_DIR` for these outputs. The local CPU CLI run from the compact input took 2.36 seconds, including export of the revised labeled figures, and reached 264 MiB peak resident memory. [Single-run notebook](../../books/genes_shift/genes_shift_measureK562SingleResponses.ipynb)

## Locating a measurement

| File | Unit of observation | Contents |
|---|---|---|
| [responses.csv](../../stats/genes_shift/genes_shift_responses.csv) | Single target × scored panel | 420 primary and 105 exploratory scores, sample sizes and library totals. |
| [marker-effects.csv](../../stats/genes_shift/genes_shift_markerEffects.csv) | Single target × marker in its panel | Treated CPM, matched-control CPM and signed log₂ change for all 38 retained genes, including individual-marker readouts. |
| [lane-qc.csv](../../stats/genes_shift/genes_shift_laneQc.csv) | Lane × target or S-control construct | Cell counts and whole-transcriptome library totals. |
| [half-scores.csv](../../stats/genes_shift/genes_shift_halfScores.csv) | Seed × target × scored panel | Two half scores and cell counts. |
| [repeatability-by-seed.csv](../../stats/genes_shift/genes_shift_repeatabilityBySeed.csv) | Seed × scored panel | Spearman correlation and the number of targets contributing both scores. |
| [repeatability.csv](../../stats/genes_shift/genes_shift_repeatability.csv) | Scored panel | Median and observed range across splits, target count and number of undefined correlations. |
| [marker-omissions.csv](../../stats/genes_shift/genes_shift_markerOmissions.csv) | Target × omitted marker in a four-marker primary panel | Full and reduced scores, their signed difference (reduced minus full), and a strict sign-reversal indicator. |
| [omission-summary.csv](../../stats/genes_shift/genes_shift_omissionSummary.csv) | Omitted marker in its panel | Full-versus-reduced target rank correlation, reversal counts and absolute score changes. |

## Validation

With the revised figures, a clean local Jupyter run rebuilt the inputs from cached GEO files and reproduced the CLI outputs in 24.28 seconds. Reusing the compact inputs took 1.81 seconds. Both runs displayed all five figures, and all eight CSVs, ten image files and the manifest matched the CLI byte for byte. The eight measurement CSVs also matched the earlier release byte for byte. A previous check with different library versions agreed on numeric table values within 10⁻¹⁵. Hosted Colab execution remains unverified.

A separate implementation rebuilt all eight in-memory tables from the signed-off count file and agreed within an absolute tolerance of 10⁻⁹. Shuffling barcode rows reproduced all eight tables exactly. A small example with different lane compositions gave zero response when the treated cells and their matched references had identical marker proportions. Other checks covered unequal library weights, an absent reference lane, odd stratum sizes, tied ranks and undefined correlations for constant vectors. [Measurement functions](../../codes/genes_shift/genes_shift_measureSingleResponses.py) · [Scoring protocol](../panel_notes/panel_notes_responseScoring.md) · [Draft map](../README.md)
