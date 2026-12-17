# Which program relationships survived PCA?

Across 105 held-out single-gene activation targets, the PCA readout preserved the sign of all six measured program correlations. Their strengths changed. The largest difference was between MHC-I loading and glycolytic enzymes: **−0.292 in measured RNA and −0.652 in PCA**. G1/S and erythroid output had correlations close to zero in both, so their matching signs carry little biological weight. [Six correlation estimates and split-half values](../../stats/embed_basis/embed_basis_programRelationships.csv) · [Run All notebook](../../books/embed_basis/embed_basis_normanRnaPca.ipynb)

![The six measured RNA and out-of-fold PCA program correlations across the same 105 single-gene activations](../../stats/embed_basis/embed_basis_figuresProgramRelationships.png)

## Recovery of each program

| Program | PCA vs RNA across 105 target shifts (ρ) | RNA split-half repeatability (ρ) | Median within-target cell agreement (ρ) | Target shift MAE (UCell units) |
| --- | ---: | ---: | ---: | ---: |
| G1/S replication | 0.671 | 0.263 | 0.510 | 0.0092 |
| MHC-I loading | 0.659 | 0.507 | 0.388 | 0.0076 |
| Glycolytic enzymes | 0.930 | 0.793 | 0.677 | 0.0093 |
| Erythroid output | 0.910 | 0.856 | 0.561 | 0.0243 |

Glycolytic and erythroid responses were the easiest to rank across perturbations. MHC-I and glycolytic scores individually carried target information, yet their joint relationship appeared much stronger after compression. The two disjoint RNA halves put that relationship at −0.318 and −0.177. G1/S had the lowest split-half repeatability. Each half had 32 cells per target and an independent half of the reference controls. The PCA–RNA comparison used the same 64 cells per target for both estimates, so its correlation can exceed split-half repeatability. [Program metrics](../../stats/embed_basis/embed_basis_programMetrics.csv) · [Labeled readout figure](../../stats/embed_basis/embed_basis_figuresProgramReadout.png) · [Target-level table](../../stats/embed_basis/embed_basis_targetShifts.csv)

## What was held out

The pilot used 6,720 single-activation cells and 1,000 controls from the S pool. The 500 fitting controls and 500 reference controls were disjoint and balanced within lane and construct. Each of five folds held out 21 complete gene targets. Only cells from the other 84 targets and fitting controls entered that fold's PCA and ridge fit. Three inner folds grouped by target selected the ridge penalty from 0.1, 1 and 10; all five outer fits selected 0.1. Each inner split refitted the PCA and the scaling of its components. [Cell assignments](../../stats/embed_basis/embed_basis_cells.csv) · [Outer fits](../../stats/embed_basis/embed_basis_outerFits.csv) · [Inner target assignments](../../stats/embed_basis/embed_basis_innerTargetFolds.csv)

The RNA reference used UCell to rank each program’s markers against 29,852 uniquely mapped genes within each cell. All 21 markers were present. PCA used 32 components from the same genes after per-cell library normalization and log transformation. For each target, both measurements subtracted reference controls from the same lane before averaging over its cells. Correlations use one resulting shift per target. [Marker coverage](../../stats/embed_basis/embed_basis_markerCoverage.csv) · [Pinned UCell implementation](https://github.com/carmonalab/pyucell/blob/v0.8.0/src/pyucell/scoring.py)

The PCA readout observes a perturbed cell’s RNA, including its marker genes. This tests how much of an expression-defined program score survives compression. A common upstream response can move two programs together, and a readout based on shared components can amplify that association. The experiment supplies no direction of regulation. V1 asked a different question: how well two single-gene measurements forecast a double activation before observing its cells. [V1 program relationships](../score_notes/score_notes_v1Relationships.md)

## Reproduction and compute

Open the [standalone notebook](../../books/embed_basis/embed_basis_normanRnaPca.ipynb) and choose **Run all**. On first use it loads the public GEO files (the compressed matrix is 1.13 GB) and the pinned gene vocabulary. The notebook embeds the signed panel and sampling inputs. It creates a private working directory for its code and writes tables and figures to the results directory printed at the top. A review of the figures and tables on GitHub requires no download of the raw matrix.

From the project root, the same run is available in a virtual environment:

```sh
python -m pip install -e '.[pca]'
cpup-rna-pca
```

Preparing the sparse cell-by-gene subset from cached GEO files took 29 seconds locally. With that subset cached, the complete CLI scoring, cross-validation and plotting run took **73 seconds** and reached **1.16 GiB peak resident memory** on the project Mac. A clean-directory notebook run took **85 seconds** with the same cache and reproduced all 14 tables, four figure files and the manifest byte for byte. Runtime varies with hardware and first-use downloads. Independent arithmetic reproduced all 30,880 per-cell UCell scores within 10⁻⁷, all 420 target shift comparisons and all six correlations. A regression test altered the held-out and reference-control scores and verified the fold’s fitted readout and predictions were unchanged. [Manifest and checksums](../../stats/embed_basis/embed_basis_manifest.json) · [Fold isolation test](../../tests/model_tests/model_tests_pcaGroupIsolation.py)

**Matched scGPT comparison.** The frozen scGPT readout uses these same barcodes, controls, folds and gene background. [RNA, PCA and scGPT results](embed_notes_scgptResults.md) · [Project status](../study_notes/README.md)
