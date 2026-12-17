# Frozen Norman double-activation pairs

All **131 observed distinct gene pairs** met the prespecified QC rules. Development contains 104 pairs and 28,281 cells. The locked test contains 27 pairs and 5,916 cells. Each pair and each matching single required at least 30 retained cells. The least-supported double had 46 cells, and the least-supported parent single had 95. The freeze used guide assignments and positive total RNA library size. [Every pair, cell count, partition and development fold](../../stats/pairs_split/pairs_split_pairs.csv) · [Release manifest](../../stats/pairs_split/pairs_split_manifest.json)

## Which targets appear in each set?

Coverage counts distinct gene pairs containing a target. Each pair contributes to the coverage of its two parents. All 105 targets below have measured single activations. Among them, 70 occur in development pairs and 37 in test pairs. [Sortable target table](../../stats/pairs_split/pairs_split_targetCoverage.csv) · [Labeled figure in SVG](../../stats/pairs_split/pairs_split_figuresTargetCoverage.svg)

| Target appears in | Count | Target names in the source guide calls |
|---|---:|---|
| Both sets | 34 | CBFA2T3, CBL, CDKN1A, CDKN1B, CEBPA, CEBPB, CEBPE, CNN1, DUSP9, ETS2, FOSB, FOXA1, FOXA3, FOXF1, FOXL2, HOXB9, IGDCC3, IKZF3, JUN, KLF1, MAP2K6, MAPK1, OSR2, PRTG, PTPN12, PTPN9, RHOXF2, SET, SGK1, SNAI1, TBX2, UBASH3A, UBASH3B, ZBTB25 |
| Development only | 36 | AHR, BAK1, BCL2L11, BPGM, C19orf26, CDKN1C, CLDN6, COL2A1, DLX2, ELMSAN1, FEV, HOXC13, IER5L, IRF1, ISL2, KIF18B, KIF2C, LHX1, LYL1, MAP2K3, MAP7D1, MEIS1, PLK4, POU3F2, RUNX1T1, SAMD1, SLC38A2, SPI1, STIL, TBX3, TGFBR2, TMSB4X, ZBTB1, ZBTB10, ZC3HAV1, ZNF318 |
| Test only | 3 | C3orf72, PRDM1, S1PR2 |
| Neither pair set | 32 | ARID1A, ARRDC3, ATL1, BCORL1, CELF2, CITED1, CKS1B, CNNM4, COL1A1, CSRNP1, EGR1, FOXO4, GLB1L2, HES7, HK2, HNF4A, HOXA13, KIAA1804, KMT2A, MAML2, MAP4K3, MAP4K5, MIDN, NCL, NIT1, PTPN1, PTPN13, RREB1, SLC4A1, SLC6A9, TP73, TSC22D1 |

![All 105 single targets grouped by development and test pair coverage](../../stats/pairs_split/pairs_split_figuresTargetCoverage.png)

Twenty-four test pairs contain two parents that each appear with another partner in development. Each of the three remaining pairs has one parent unique to test doubles. Those pairs are C3orf72 + FOXL2, CBFA2T3 + PRDM1, and S1PR2 + SGK1. The model will have a measured single response for both parents in all 27 cases.

**Unit of evaluation.** One row is one unordered double activation, with every associated cell, construct version and lane in the same partition. Both single activations are available for every eligible pair. A gene may occur in several training and test pairs. This is the intended deployment setting. Generalizing to previously unmeasured genes, healthy tissue or another experiment would require a different test.

## How the split was frozen

1. Join guide calls to the expression barcode axis. Keep cells with passing guide coverage, an assigned guide, a single cell per barcode and a positive library. Group both guide orders and all construct variants by the sorted pair of gene symbols. Apply the 30-cell eligibility threshold to the pair and each parent single.
2. Sort eligible pair keys lexicographically and permute them with NumPy’s default generator using seed 4480. The first 27 form the test set. All cells and guide variants of a pair share its partition.
3. Sort the 104 development keys, shuffle with seed 4481, and take five consecutive balanced blocks with NumPy `array_split`. Folds 1–5 contain 21, 21, 21, 21 and 20 pairs. The manifest identifies the preassigned D and T control pools by barcode hashes. D controls will supply the development references. T controls are reserved for the final evaluation.

The CLI command `PYTHONPATH=src python3 -m cdse_panel.pair_split_cli` reproduces the release from the four public GEO inputs. It checks their hashes against the earlier audit and preserves an existing frozen partition. The standalone notebook displays the full target table and labeled figure. [Run-all notebook](../../books/pairs_split/pairs_split_freezeNormanPairSplit.ipynb) · [Guide and control definitions](../assay_notes/assay_notes_interventionsAndControls.md)

[Draft map](../README.md) · [Estimating program-specific mixing weights](../model_notes/model_notes_mixingWeights.md) · [Prediction errors, uncertainty and figures](score_notes_metricsAndFigures.md)
