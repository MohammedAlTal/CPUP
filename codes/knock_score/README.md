# Wessels replication

Assess shared program responses under RNA knockdown in THP-1 cells.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/knock_score/README.md) · [Analysis notebooks](../../books/knock_score/README.md)

## Python modules

| File | Description |
| --- | --- |
| [knock_score_cohortAuditWesselsGeo.py](knock_score_cohortAuditWesselsGeo.py) | Check the supplied Wessels annotations against the original GEO metadata by barcode. |
| [knock_score_errorWessels.py](knock_score_errorWessels.py) | Build matched THP-1 splits and retain the original full-view reference and lane-deletion control. |
| [knock_score_errorWesselsViews.py](knock_score_errorWesselsViews.py) | Recompute nonlinear single-cell program means and double-minus-singles residuals for disjoint sets. |
| [knock_score_plotErrorWessels.py](knock_score_plotErrorWessels.py) | Track all eight programs through within-view, crossed and parent-weighted estimates. |
| [knock_score_plotWesselsEvidence.py](knock_score_plotWesselsEvidence.py) | Draw six THP-1 RNA correlations alongside separate assays of one published target pair. |
| [knock_score_retrievalWessels.py](knock_score_retrievalWessels.py) | Extract a control-selected THP-1 endpoint and separate primary and corroborating measurements. |
| [knock_score_wesselsAnalysis.py](knock_score_wesselsAnalysis.py) | Refit the specified methods under four measurement choices and save paired comparisons. |
| [knock_score_wesselsArrayCheck.py](knock_score_wesselsArrayCheck.py) | Compare the two observed array orientations within a pair using a common D reference. |
| [knock_score_wesselsComparisons.py](knock_score_wesselsComparisons.py) | Align each method by pair and program and resample differences on complete pairs. |
| [knock_score_wesselsCountAudit.py](knock_score_wesselsCountAudit.py) | Compare every local count with GEO and reconstruct the two published RNA fields per lane. |
| [knock_score_wesselsEnsemble.py](knock_score_wesselsEnsemble.py) | Apply the frozen Norman training procedure with new THP-1 measurements and no locked rows. |
| [knock_score_wesselsExtract.py](knock_score_wesselsExtract.py) | Verify source labels and extract only eligible RNA markers, library sizes and sampling strata. |
| [knock_score_wesselsFreeze.py](knock_score_wesselsFreeze.py) | Bind the label-only split, eligible markers and protocol before reading double responses. |
| [knock_score_wesselsMeasurements.py](knock_score_wesselsMeasurements.py) | Build aligned single, half-sample and double scores with one reference per measurement role. |
| [knock_score_wesselsReplicationCli.py](knock_score_wesselsReplicationCli.py) | Check the frozen THP-1 design, extract the cells and reproduce all four fits. |
| [knock_score_wesselsSingleCells.py](knock_score_wesselsSingleCells.py) | Verify the single and negative labels, then balance control roles within lanes and constructs. |
| [knock_score_wesselsSingleCli.py](knock_score_wesselsSingleCli.py) | Screen Wessels manual and Hallmark measurements using supported singles and S controls. |
| [knock_score_wesselsSingleCounts.py](knock_score_wesselsSingleCounts.py) | Read only selected CSR rows, recompute endogenous RNA totals and screen markers using S controls. |
| [knock_score_wesselsSingleScreen.py](knock_score_wesselsSingleScreen.py) | Compare cell-half target rankings for each supplied panel and for pair parents alone. |
