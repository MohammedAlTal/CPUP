# RNA and PCA validation

Compare direct RNA program measurements with PCA-derived predictions.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/embed_basis/README.md) · [Analysis notebooks](../../books/embed_basis/README.md)

## Python modules

| File | Description |
| --- | --- |
| [embed_basis_extractPcaCounts.py](embed_basis_extractPcaCounts.py) | Stream the raw matrix, retaining only the sampled barcodes and shared genes. |
| [embed_basis_fitPcaPilot.py](embed_basis_fitPcaPilot.py) | Cross-fit the PCA readout across whole targets with training-only nested ridge selection. |
| [embed_basis_fitPcaReadout.py](embed_basis_fitPcaReadout.py) | Fit centered PCA and scaled ridge readouts on training cells, then transform evaluation cells. |
| [embed_basis_laneMatchedPcaShifts.py](embed_basis_laneMatchedPcaShifts.py) | Subtract same-lane reference means from each target cell and average its program responses. |
| [embed_basis_normalizePcaCounts.py](embed_basis_normalizePcaCounts.py) | Scale each cell to 10,000 common-background counts and take log1p on its nonzeros. |
| [embed_basis_plotPcaReadout.py](embed_basis_plotPcaReadout.py) | Show prediction accuracy and measured split-half repeatability for each RNA program. |
| [embed_basis_plotPcaRelationships.py](embed_basis_plotPcaRelationships.py) | Plot all six RNA and PCA rank correlations with their signed differences. |
| [embed_basis_preparePcaInputs.py](embed_basis_preparePcaInputs.py) | Verify the Norman release, select the cells and common vocabulary, and score the matched raw counts. |
| [embed_basis_rnaPcaAnalysis.py](embed_basis_rnaPcaAnalysis.py) | Measure four programs, predict held-out single targets from PCA and publish the six relationships. |
| [embed_basis_rnaPcaCli.py](embed_basis_rnaPcaCli.py) | Read cache paths and run the whole-target RNA versus PCA comparison. |
| [embed_basis_scorePcaCells.py](embed_basis_scorePcaCells.py) | Score the fixed markers against all shared genes using the prespecified CPU UCell ranks. |
| [embed_basis_selectPcaCells.py](embed_basis_selectPcaCells.py) | Draw lane-stratified cells, split control and repeatability roles, and hold out complete targets. |
| [embed_basis_stratifiedPcaSample.py](embed_basis_stratifiedPcaSample.py) | Allocate a proportional sample across nonempty strata and draw barcodes without replacement. |
| [embed_basis_summarizePcaPilot.py](embed_basis_summarizePcaPilot.py) | Compare matched RNA and out-of-fold PCA shifts, split-half repeatability and the six correlations. |
