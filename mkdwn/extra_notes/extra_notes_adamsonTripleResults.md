# One measured three-target RNA contrast in K562

In the independent Adamson K562 epistasis dataset, the ATF6 + EIF2AK3 (PERK) + ERN1 (IRE1α) triple had an unfolded-protein-response RNA score **0.250 log₂ units above** its expectation from the measured lower-order arms under tunicamycin. The two disjoint cell halves gave +0.190 and +0.312. Removing ATF6 and ERN1 from the 20-marker readout gave +0.222 (+0.191 and +0.253 in the two halves). All genes and treatments were prespecified. This control checks whether the two directly targeted marker transcripts dominate the program contrast. [Frozen design](extra_notes_adamsonTripleProtocol.md) · [Primary study and treatment assignments](https://pmc.ncbi.nlm.nih.gov/articles/PMC5315571/)

![Third-order contrast for the unfolded protein response under three treatments, with and without directly targeted marker genes](../../stats/three_genes/three_genes_figuresUprThirdOrder.png)

| Exposure | Eligible cells | UPR contrast (log₂) | Half A / half B | Contrast excluding the two targeted markers |
|---|---:|---:|---:|---:|
| Tunicamycin | 4,995 | +0.250 | +0.190 / +0.312 | +0.222 |
| Thapsigargin | 4,423 | −0.056 | +0.010 / −0.114 | −0.092 |
| DMSO vehicle | 4,076 | +0.014 | +0.022 / −0.023 | +0.015 |

Each exposure included an unperturbed-target arm with three negative-control guides, the three single knockdowns, all three doubles and the triple. We summed endogenous transcript counts separately in each arm, calculated log₂(CPM + 0.05) and averaged the matched markers. For each treatment and program we compared the triple with the sum of the three measured doubles minus the three singles plus the control. The difference is the three-way interaction on this log-RNA scale. For example, a positive contrast describes excess over the lower-order expectation even if the program remains below its same-treatment control. [All eight arm scores](../../stats/three_genes/three_genes_armScores.csv) · [All 96 primary and 96 direct-target-removal contrasts](../../stats/three_genes/three_genes_thirdOrder.csv)

**Cell and marker coverage.** Of 15,006 expression barcodes, 13,494 matched an intended construct under the published good-coverage, single-assignment filters. The join excluded 22 otherwise eligible guide calls with no matching expression barcode. Both control barcodes were pooled only within their treatment. All 32 primary programs retained at least four mapped genes. Across them, 742 of the frozen 749 distinct genes were present by exact stable ID, corresponding to 780 of 787 marker memberships. The 850/858 count in the registration's metadata feasibility sentence included all marker memberships, including those belonging to sensitivity programs. The prespecified 32 primary outcomes determine the results here. [Per-arm cell counts](../../stats/three_genes/three_genes_armSupport.csv) · [Marker-by-marker coverage](../../stats/three_genes/three_genes_markerCoverage.csv)

**Interpretation.** One triple identity under three exposures demonstrates that the project readout can measure a higher-order RNA contrast when all constituents are present. Each exposure corresponds to a different capture group, and the two stress treatments used different exposure times. The split-cell measurements assess within-capture sampling. This dataset does not estimate prediction performance across new triples, support a treatment-by-genotype causal comparison across replicates, or establish pathway flux. [Geo series file list with compressed sizes](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE90nnn/GSE90546/suppl/filelist.txt) · [Input file SHA-256 and matrix dimensions](../../stats/three_genes/three_genes_source.json)

## Reproduce

From the checkout, regenerate arm scores, third-order contrasts and the figure using the tracked pooled integer counts. The raw pooling entry point streams the four original GEO supplements, stored in a local cache, to reconstruct those counts.

```sh
PYTHONPATH=src python -m cdse_panel.adamson_triple.third_order
PYTHONPATH=src python -m cdse_panel.adamson_triple.plot_third_order
```

To rerun pooling, download the four compressed supplements from the [sample directory](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2406nnn/GSM2406677/suppl/) into one cache directory. Pass it via `PYTHONPATH=src python -m cdse_panel.adamson_triple.pool_counts --cache /path/to/cache`, then run the two commands above.
