# One three-target perturbation in Adamson K562

Use only GEO sample GSM2406677, the 10X005 epistasis experiment, and the frozen 32 shared program definitions. The authors assign barcode suffixes 1, 2 and 3 to tunicamycin, thapsigargin and DMSO, respectively. Estimate each contrast within its own treatment and capture group. The two stress treatments were sampled at different times. [GEO sample files](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2406nnn/GSM2406677/suppl/) · [Adamson et al., Methods and Figure S1C](https://pmc.ncbi.nlm.nih.gov/articles/PMC5315571/)

## Metadata and eligibility

Join the expression barcode axis to the published cell-identity calls. Require good guide coverage, one assigned cell, and one of the seven intended targeting constructs or either of the two three-guide negative-control barcodes. Pool the two negative-control labels within the same treatment. Require at least 30 assigned cells per arm and all eight arms. Publish cell counts for each arm and control barcode. A metadata-only check found all eight arms in each treatment. The study contains one distinct triple and no independent treatment replicate within a capture stratum.

## RNA measurement

Sum endogenous UMIs separately for each of the eight arms. Divide each gene's counts by all endogenous UMIs in that arm and multiply by one million. For each program average log2(CPM + 0.05) over its uniquely matched stable Ensembl marker IDs with equal weight. Use the same matched markers in every arm. Report unavailable markers, require at least four mapped genes, and retain all direct target genes in the primary calculation. The feature-axis audit found 850 of 858 marker memberships by exact stable ID. In a separate sensitivity check remove ATF6, ERN1 (IRE1) and EIF2AK3 (PERK) wherever they are markers. [Frozen definitions](../../stats/panel_fixed/panel_fixed_markers.csv)

## Third-order contrast

For each treatment and program report the eight program scores and the triple minus the three doubles plus the three singles minus the control. A positive value means the triple RNA program is above the expectation formed from its observed singles and doubles on this log scale. Use one within-arm split of sorted cell barcodes with seed 4480, balanced within each treatment and construct, as a technical sensitivity. Recompute the full contrast on the two disjoint halves. Report all 32 programs and all three strata. Summarize the unfolded protein response as the prespecified example, including its direct-target removal check. Use descriptive log2 units and give no biological-replicate confidence interval or triple-generalization accuracy estimate.
