# Marker-masking experiment

Remove program markers or matched random genes and compare representation measurements.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/genes_masks/README.md) · [Analysis notebooks](../../books/genes_masks/README.md)

## Python modules

| File | Description |
| --- | --- |
| [genes_masks_maskedEmbeddings.py](genes_masks_maskedEmbeddings.py) | Encode a paired mask in resumable chunks and record which expressed genes occupy token slots. |
| [genes_masks_maskedPca.py](genes_masks_maskedPca.py) | Drop the masked count columns before library scaling and refit the original nested PCA readout. |
| [genes_masks_maskedTokens.py](genes_masks_maskedTokens.py) | Delete genes before binning and sample with fixed per-barcode gene priorities and tie draws. |
| [genes_masks_maskingAnalysis.py](genes_masks_maskingAnalysis.py) | Reconstruct the frozen inputs and publish the matched RNA recovery and relationship comparisons. |
| [genes_masks_maskingCli.py](genes_masks_maskingCli.py) | Select the device and data paths for the marker and matched-control comparison. |
| [genes_masks_maskingContrasts.py](genes_masks_maskingContrasts.py) | Resample all methods on the same targets and compare marker removal with both controls. |
| [genes_masks_maskingDesign.py](genes_masks_maskingDesign.py) | Match each marker to three random non-target genes using only the fitting controls. |
| [genes_masks_maskingPcaFits.py](genes_masks_maskingPcaFits.py) | Cache the five-fold PCA fits by gene mask, verified data, fitting code and software versions. |
| [genes_masks_maskingReadouts.py](genes_masks_maskingReadouts.py) | Fit both readouts under identical masks and verify all target, fold and measured RNA identities. |
| [genes_masks_maskingStatistics.py](genes_masks_maskingStatistics.py) | Re-rank sampled targets and evaluate program recovery and all six relationships per arm. |
| [genes_masks_maskingSummary.py](genes_masks_maskingSummary.py) | Average four program scores and six absolute RNA correlation gaps within each mask first. |
| [genes_masks_maskingTokenAudit.py](genes_masks_maskingTokenAudit.py) | Check masked slots, unchanged token order and the exact number of replacement genes per cell. |
| [genes_masks_plotMaskContrasts.py](genes_masks_plotMaskContrasts.py) | Show the change in absolute RNA correlation error with paired target bootstrap ranges. |
| [genes_masks_plotMaskReadout.py](genes_masks_plotMaskReadout.py) | Label program rank agreement and absolute error for the original, marker and control inputs. |
| [genes_masks_plotMaskRelationships.py](genes_masks_plotMaskRelationships.py) | Compare all six signed correlations and average absolute RNA gaps across matched masks. |
| [genes_masks_responseHalfMask.py](genes_masks_responseHalfMask.py) | Permute sorted cell positions within each block and deal alternating positions into half A. |
