# How much of the frozen panel does a dosage assay measure?

The Domingo K562 capture panel measured **four of the 749 registered marker genes**: ATIC, DDIT3, GAPDH and PKM. No program met the four-marker minimum. Only glycolysis had two measured markers. The other partial programs had one each, with DDIT3 shared by the ATF4 and unfolded-protein programs. This targeted assay can test individual transcript responses to graded regulator expression. It cannot provide the original 32 program scores. [Stable-ID coverage](../../stats/doses_assay/doses_assay_markerCoverage.csv) · [Capture manifest and processed contrasts](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE257547)

We compared linear and saturating curves for the four measured transcripts, separately within each of four regulator labels and each CRISPR activation or inhibition arm. Each guide was held out of its curve fit. The predictor was the guide's **measured regulator RNA shift**. The outcome was a trans transcript's reported mean log₂ shift relative to the neutral guide condition. Across the 32 regulator–arm–readout comparisons, mean absolute error was **0.02815** for linear and **0.02857** for saturating curves. The linear model had lower error in 15 of 32 comparisons. Neither ordering describes the entire dose-response assay. These data measure experimentally graded expression. Testing DNA copy amplification would require copy-number measurements. [Guide-holdout scores](../../stats/doses_assay/doses_assay_guideHoldouts.csv) · [Frozen comparison](extra_notes_gradedExpressionDesign.md) · [Original study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12803512/)

To reproduce, download the two supplementary archives named in the [source receipt](../../stats/doses_assay/doses_assay_sources.json) from [GEO](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE257nnn/GSE257547/suppl/), then run the following from the repository root.

```sh
PYTHONPATH=src python -m cdse_panel.external_dosage.evaluate_dosage --source /path/to/GSE257547
```
