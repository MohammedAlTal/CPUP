# Higher-order responses and perturbation strength

For expression or a fixed program score on a declared scale, the third-order contrast is the triple minus the three doubles, plus the three singles, minus the control. This removes every measured lower-order term. Use the same markers, control, assay, time and biological context across all eight terms. Estimate uncertainty at the experimental replicate level where available. If a constituent double is missing, record the departure from the singles-based forecast and identify the missing contrast.

| Source | Proposed use | Eligibility check |
|---|---|---|
| Joung stem-cell TF overexpression | The publication reports 10 singles, 44 doubles and three triples. The metadata audit found no neutral-only reference in the processed cohort. A future control-referenced evaluation requires an independently verified matched baseline; an absolute-profile comparison would require its own frozen definition. | Verify controls, parent singles and cell support. Require all constituent doubles for third-order estimation. [Metadata audit](extra_notes_joungAudit.md) · [Primary paper](https://doi.org/10.1016/j.cell.2022.11.026) |
| Adamson K562 ER stress | Three ER-stress sensors measured in all single, double and triple CRISPRi configurations. Ask whether lower-order effects explain the triple within a stress condition. | Match treatment and controls. Publish the eight contributing scores. The biological design contains one triple identity. [GSE90546](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE90546) · [Adamson et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5315571/) |
| Pacalin mixed activation and repression | The K562 study designed 22 double-guide constructs, 18 bidirectional. Estimate effects for combinations with both matching singles. | Distinguish designed constructs, incidental co-detection and distinct gene pairs. [Existing audit](../assay_notes/assay_notes_externalReplication.md) · [Pacalin et al.](https://www.nature.com/articles/s41587-024-02213-3) |

## Does response saturate with gene dosage?

The Domingo K562 study includes graded activation and inhibition with targeted RNA. Audit which markers are measured. Model target expression along a continuous axis. Compare a linear response with a low-complexity saturating curve, then inspect residuals for nonmonotonicity. Hold out expression levels or constructs, report coverage, and identify any extrapolation. A copy-number analysis would need measured DNA, controls for lineage and focal versus arm-wide gains, and removal of cis markers when scoring downstream programs. [Domingo et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12803512/) · [GSE257547](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE257547) · [DepMap](https://depmap.org/portal/data_page/)

## Erythroid follow-up

The CNN1 + UBASH3A observation motivates independent validation in matched K562 backgrounds with control, both singles and the pair. Slide 15 distinguishes the timing of erythroid RNA changes, changes in hemoglobin, and evidence for mediation by an earlier signal. Computationally, identify the markers driving the shift and its dependence on cell-state composition. Before offering a public replication, verify the same combination and comparable endpoints. An independent time-resolved or interventional measurement is needed to explain the upstream mechanism.

[Planning index](../README.md)
