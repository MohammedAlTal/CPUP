# Norman gene-selection control

Compare high-variance genes with genes near co-response cluster centers.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/genes_ranks/README.md) · [Analysis notebooks](../../books/genes_ranks/README.md)

## Python modules

| File | Description |
| --- | --- |
| [genes_ranks_fitSelectionControl.py](genes_ranks_fitSelectionControl.py) | Fit shuffled variance-selected genes and replay shuffled cluster-center genes on Norman. |
| [genes_ranks_fitWesselsSelection.py](genes_ranks_fitWesselsSelection.py) | Compare the two registered gene selectors on whole-target Wessels double knockdowns. |
| [genes_ranks_package.py](genes_ranks_package.py) | Whole-target comparison of two Norman gene-selection rules. |
| [genes_ranks_reconstructCenterPool.py](genes_ranks_reconstructCenterPool.py) | Independently reconstruct the cluster-selected gene IDs from ranked single responses. |
| [genes_ranks_shuffledPoolProfiles.py](genes_ranks_shuffledPoolProfiles.py) | Average seven groups of ten genes after sorting each pool by the shared random ranks. |
| [genes_ranks_varianceMarkers.py](genes_ranks_varianceMarkers.py) | Rank 70 genes on training-single population variance and break ties by stable ID. |
| [genes_ranks_verifyCenterDraws.py](genes_ranks_verifyCenterDraws.py) | Compare both archived error summaries for every shuffled center-pool draw. |
| [genes_ranks_verifySelectionFits.py](genes_ranks_verifySelectionFits.py) | Check the frozen gene lists and replay sample predictions with independent sklearn fits. |
