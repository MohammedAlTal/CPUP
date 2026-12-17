# How stable are the six program relationships?

The G1/S–glycolysis association stays positive when measured in disjoint cell halves or adjusted for the other two programs. The G1/S–MHC-I association is more sensitive to that adjustment. Both readouts make the latter relationship look stronger than it appears in measured RNA. [Figure](../../stats/links_check/links_check_edgeContrasts.png) · [Editable SVG](../../stats/links_check/links_check_edgeContrasts.svg)

| Program pair | RNA ρ | Cross-half ρ | Partial ρ | PCA minus RNA, 95% interval | scGPT minus RNA, 95% interval |
| --- | ---: | ---: | ---: | ---: | ---: |
| G1/S and MHC-I | −0.201 | −0.149 | −0.064 | −0.208 [−0.411, −0.015] | −0.346 [−0.546, −0.146] |
| G1/S and glycolysis | +0.424 | +0.312 | +0.398 | +0.146 [−0.014, +0.301] | +0.214 [+0.056, +0.380] |
| G1/S and erythroid output | −0.024 | −0.057 | +0.100 | −0.026 [−0.211, +0.162] | −0.124 [−0.312, +0.072] |
| MHC-I and glycolysis | −0.292 | −0.247 | −0.292 | −0.361 [−0.526, −0.202] | −0.222 [−0.402, −0.045] |
| MHC-I and erythroid output | −0.126 | −0.098 | −0.224 | +0.111 [−0.065, +0.282] | +0.101 [−0.076, +0.279] |
| Glycolysis and erythroid output | −0.296 | −0.282 | −0.359 | −0.120 [−0.236, −0.009] | −0.140 [−0.276, −0.006] |

## Measurements and uncertainty

- **Full RNA** uses the 105 targets’ lane-matched UCell shifts from the representation pilot. PCA and scGPT estimate these shifts from the same cells using target-held-out readouts. A negative difference means the readout produced a more negative rank correlation. [Pilot design and results](embed_notes_scgptResults.md)
- **Cross-half RNA** correlates one program in half A with the other in half B, swaps the halves and averages the two coefficients. The pilot used disjoint target cells and disjoint lane-matched reference cells. Each reference mean is shared across its lane. The fair comparison for shared measurement effects uses the average of A–A and B–B as the same-half estimate, since both comparisons then use equal cell counts. All six same-minus-opposite intervals include zero. For G1/S and glycolysis the difference was +0.069 [−0.006, +0.145]. One fixed cell split leaves uncertainty about sensitivity to a new split. [RNA half measurements](../../stats/embed_basis/embed_basis_halfShifts.csv)
- **Partial ρ** is the correlation of residual ranks after linear adjustment for the other two program ranks within the same source. The G1/S–MHC-I partial RNA interval spans −0.245 to +0.121. Shared perturbations, technical variation and cell states could all contribute to the observed associations. These estimates establish neither regulatory direction nor direct interactions.
- **Paired intervals** use 5,000 bootstrap samples of 105 targets with replacement, seed 4512. A single sample indexes every program, method and half. Each draw recomputes ranks with average ties and both contrasts before taking the 2.5th and 97.5th percentiles across draws. The intervals describe sensitivity to the target mix conditional on the fitted readouts, measured cells and controls. They are pointwise, with no adjustment for multiple comparisons. [All estimates and intervals](../../stats/links_check/links_check_edgeEstimates.csv)

## Reproduce

Run `PYTHONPATH=src python -m cdse_panel.edge_stability_cli` at the project root. The command checks both frozen input hashes and uses the archived target shifts. Independent calculations matched the 30 archived within-source coefficients, all 18 partial correlations using rank residuals, and the G1/S–MHC-I scGPT contrast interval using a separate Spearman implementation. [Receipt](../../stats/links_check/links_check_manifest.json) · [Next representation checks](embed_notes_edgeAndFeatureValidation.md) · [Draft map](../README.md)
