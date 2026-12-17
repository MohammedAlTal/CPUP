# What the readouts recover without the marker genes

**Both readouts still ranked many target responses correctly after all 21 marker genes were hidden.** Removing those genes reduced rank agreement more than removing comparably expressed genes. The largest drop was for MHC-I loading in scGPT. Recovering individual programs was easier than recovering the strength of their relationships.

[Run All notebook](../../books/genes_masks/genes_masks_normanMasking.ipynb) · [Design and controls](embed_notes_maskingDesign.md) · [Summary by mask](../../stats/genes_masks/genes_masks_summary.csv) · [All 4,200 shift estimates](../../stats/genes_masks/genes_masks_targetShifts.csv)

## What changed after removal?

We used 7,720 cells from the original single-activation experiment, with the same five target folds and RNA measurements throughout. Both readouts were refitted for each input condition. Each random set removed 21 distinct non-marker genes matched on mean expression and detection in 500 fitting controls. The three matched sets share no genes with one another or with the 105 perturbed targets.

| Readout and inputs | Mean target rank ρ ↑ | Mean shift error ↓ | Mean absolute correlation gap ↓ |
|---|---:|---:|---:|
| PCA, unmasked | 0.793 | 0.01258 | 0.162 |
| PCA, matched random mean | 0.792 | 0.01258 | 0.162 |
| PCA, markers removed | 0.778 | 0.01335 | 0.179 |
| scGPT, unmasked | 0.785 | 0.01479 | 0.188 |
| scGPT, matched random mean | 0.780 | 0.01476 | 0.185 |
| scGPT, markers removed | 0.736 | 0.01678 | 0.201 |

Rank agreement compares each readout with measured RNA over 105 held-out targets, averaged across four programs. Shift error measures the mean absolute difference in UCell units. For the final column we calculated the six absolute differences between predicted and measured program correlations, averaged them within a mask, and then averaged across the three random masks where applicable.

**The clearest example is MHC-I.** scGPT's MHC-I target rank correlation fell from 0.670 under matched random removal to 0.583 with the markers hidden. The change was −0.087 with a paired 95% range of −0.149 to −0.035. PCA changed from 0.659 to 0.645 for that program. In contrast, glycolysis remained easy to rank with the markers hidden, at 0.919 for PCA and 0.896 for scGPT. All markers were removed together. We cannot assign the MHC-I change to any one gene.

[Program recovery figure](../../stats/genes_masks/genes_masks_figuresReadout.png) · [Editable SVG](../../stats/genes_masks/genes_masks_figuresReadout.svg) · [Individual program metrics](../../stats/genes_masks/genes_masks_programMetrics.csv) · [Marker matches](../../stats/genes_masks/genes_masks_matches.csv)

## All six relationships

[Compare all six edges before and after marker removal](../../stats/graph_guide/graph_guide_figuresMaskingNetworks.png) or open the [interactive networks](../../stats/graph_guide/README.md) locally and choose the single-activation analysis to inspect matched random removals.

![Six measured and recovered correlations under unmasked, marker-removed and matched random conditions](../../stats/genes_masks/genes_masks_figuresRelationships.png)

- **MHC-I and glycolysis** had the largest absolute error under masked PCA. Measured ρ was −0.292. Masked PCA gave −0.674 and masked scGPT gave −0.546. The tendency for these programs to move in opposite directions looks stronger in both readouts.
- **G1/S and glycolysis** remained positively associated. The masked estimates were +0.590 and +0.597, above the RNA value of +0.424.
- **MHC-I and erythroid output** illustrate the risk of counting correct signs. Masked scGPT gave +0.013, close to zero, against measured −0.126. The paired unmasked scGPT estimate was already near zero (−0.003). A biological interpretation of this sign change would be premature.

[Editable SVG](../../stats/genes_masks/genes_masks_figuresRelationships.svg) · [All six correlations for each of ten fits](../../stats/genes_masks/genes_masks_programRelationships.csv)

## Which differences are stable across targets?

The table gives marker removal minus the mean of three matched random removals. We resampled the 105 targets together across all methods, masks and programs 5,000 times. Ranges are the middle 95% of those draws.

| Change | PCA | scGPT |
|---|---:|---:|
| Mean target rank ρ | −0.0147 [−0.0233, −0.0074] | −0.0435 [−0.0655, −0.0247] |
| Mean shift error | +0.00077 [+0.00048, +0.00106] | +0.00202 [+0.00163, +0.00242] |
| Mean absolute correlation gap | +0.0170 [+0.0044, +0.0291] | +0.0165 [−0.0126, +0.0442] |

Both readouts lost some target ranking accuracy. The average gap across relationships increased by about 0.017 for each method. The scGPT range includes zero, so the direction of its change in relationship accuracy remains uncertain. The differences are calculated before rounding. Ranges condition on the fitted readouts and masks and omit refitting, new reference pools and alternative gene sets. Three masks are a limited comparison. Individual edges are exploratory.

[Paired difference figure](../../stats/genes_masks/genes_masks_figuresContrasts.png) · [Editable SVG](../../stats/genes_masks/genes_masks_figuresContrasts.svg) · [All contrasts](../../stats/genes_masks/genes_masks_contrasts.csv)

## Why this baseline differs from the pilot

The previous scGPT implementation drew a new permutation of the expressed genes. Here we gave each gene a stable random priority per cell, then filled only the slots freed by a deletion. We reran the unmasked scGPT baseline with this same sampler. Its mean absolute correlation gap was 0.188 versus 0.191 in the [original pilot](embed_notes_scgptResults.md). All comparisons above use the paired rerun.

On average, 13.65 of the 21 markers were detected per cell and 5.61 reached the unmasked scGPT input. All 7,720 masked inputs contained zero markers. Matched removal displaced 5.49 to 5.75 tokens per cell. Every retained token preserved its relative order. Quantile bins were recomputed on retained counts. PCA removed the genes before recomputing library totals. [Token audit](../../stats/genes_masks/genes_masks_tokenAudit.csv) · [Checks for hidden information](../../tests/model_tests/model_tests_masking.py)

The encoder was frozen. PCA selected the smallest ridge penalty and scGPT selected the largest in all 25 outer fits apiece. The dimensions and sampling rules also differ. These results describe the two fitted pipelines. They cannot isolate a pretraining effect. The remaining transcriptome still contains information about cell state and contributes to the ranks used in the full RNA scores. The results support partial recovery of those scores after observing a perturbed cell. They do not establish regulatory direction or predict an unseen double perturbation. [Fitted models](../../stats/genes_masks/genes_masks_outerFits.csv) · [Interpretation](../panel_notes/panel_notes_biologicalScope.md)

## Reproduce or review

Open the [standalone notebook](../../books/genes_masks/genes_masks_normanMasking.ipynb) and choose **Run All**. In auto mode, a compatible Apple or NVIDIA GPU runs the full experiment and reuses verified cached work when available. A fresh GPU runtime downloads about 1.34 GB of public counts and weights. On CPU the notebook uses the saved target predictions, verifies all 40 program results and 60 relationships, recomputes the bootstrap and redraws the figures. Choose *review* in the first cell to use this faster path on any machine.

Local Apple GPU inference for the five conditions took about 26 minutes total. The five PCA comparisons ran concurrently on CPU. The subsequent GPU notebook replay reused the cached PCA fits and scGPT vectors, refit the scGPT readouts and reproduced all 16 output files byte for byte. CPU review passed separately in an empty working directory. Hosted Colab execution remains untested. The original doubles and the v1 test were outside this study.

From the project root the full CLI equivalent is

```sh
python -m pip install -e '.[scgpt]'
cpup-masking
```

[Output hashes and provenance](../../stats/genes_masks/genes_masks_manifest.json) · [Project decisions](../study_notes/study_notes_expansionDecisions.md) · [Project map](../README.md)
