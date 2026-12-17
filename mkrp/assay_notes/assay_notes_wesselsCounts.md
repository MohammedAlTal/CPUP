# Why the Wessels RNA totals differ

**The local THP-1 count matrix matches GEO exactly.** We compared all 30,707 selected cells against the four original gene-expression and guide-capture matrices in [GSE213957](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213957). Every entry agreed, including all 90,716,135 nonzero entries. The barcodes, lanes, array assignments, condition labels and two RNA summary fields also matched the separate GEO metadata. This resolves the denominator question in the [initial audit](assay_notes_cohortPreflight.md).

## Reconstructing the published totals

The expression and guide matrices share a feature axis. Their feature types and identifiers explain the local column order.

| Local columns, zero-based | Features | Counts across selected cells | Role |
|---|---:|---:|---|
| 0–20,630 | 20,631 | 321,216,387 | Human Ensembl gene expression, the primary denominator |
| 20,631–20,638 | 8 | 138,784 | Engineered transcripts with the GEO Gene Expression label |
| 20,639–21,051 | 413 | 1,576,100 | Guide capture, excluded from both RNA denominators |

For each of the four lanes, count the barcodes where each Gene Expression feature is detected **before restricting to the selected THP-1 cells**. Keep features detected in at least three barcodes in that lane. After matching the selected barcodes, summing counts and counting detected features reconstructs both published RNA fields exactly in every cell. This is an empirical reconstruction. The preprocessing code used by the authors may differ.

The lane filter removes 1,609 expression UMIs across 1,508 cells. The reported total is therefore 321,216,387 + 138,784 − 1,609 = **321,353,562**. For forecasting we recommend the same 20,631 human features in every lane, with the published RNA totals as a denominator sensitivity check. Changing only the denominator leaves marker counts fixed and tests a narrower question than repeating all preprocessing.

| Lane | GEO barcodes | THP-1 cells matched | Expression features passing lane filter | Cells with both RNA summaries reproduced |
|---|---:|---:|---:|---:|
| L1 | 8,112 | 3,467 | 16,322 | 3,467 |
| L2 | 18,194 | 8,248 | 16,410 | 8,248 |
| L3 | 23,013 | 8,304 | 16,401 | 8,304 |
| L4 | 22,662 | 10,688 | 16,546 | 10,688 |

GEO uses the same symbol for two Ensembl records in 15 cases. Two more symbols occur on both expression and guide features. The H5AD appends `-1` to the second record for each collision. Among the 96 supplied manual and Hallmark sets, seven contain **SOD2**. The original pilot's exact-symbol match included ENSG00000112096 (7,650 counts) and omitted ENSG00000285441 (153 counts). Use explicit Ensembl mappings for any new endpoint containing these symbols. [All duplicated labels, IDs and counts](../../stats/knock_count/knock_count_duplicateSymbols.csv)

## Reproduce the check

The default cache is `~/Library/Caches/cdse`. Download the [four-lane archive](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE213nnn/GSE213957/suppl/GSE213957_THP1-CaRPool-seq_and_GSE213957_HEX293FTstabRNA.tar.gz) and [metadata](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE213nnn/GSE213957/suppl/GSE213957_THP1-CaRPool-seq.metadata.tsv.gz) there, or pass their directory with `--cache`. The audit uses the local H5AD, h5py, SciPy, NumPy and pandas.

```sh
PYTHONPATH=src python -m cdse_panel.wessels_count_audit
```

[Code](../../codes/knock_score/knock_score_wesselsCountAudit.py) · [Lane totals](../../stats/knock_count/knock_count_laneAudit.csv) · [Input checksums](../../stats/knock_count/knock_count_manifest.json) · [Original study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10030154/) · [Single-perturbation pilot](assay_notes_wesselsSingles.md)
