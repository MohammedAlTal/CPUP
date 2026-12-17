# Gene-grouping control

Shuffle selected genes among equal-sized panels to isolate the value of their original grouping.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/genes_group/README.md)

## Python modules

| File | Description |
| --- | --- |
| [genes_group_fitGroupingControl.py](genes_group_fitGroupingControl.py) | Replay Norman whole-target ridge with equal-size redistributions of fixed selected genes. |
| [genes_group_groupingPriorities.py](genes_group_groupingPriorities.py) | Assign one shared random rank per eligible gene in each of the 499 registered draws. |
| [genes_group_package.py](genes_group_package.py) | Test co-response grouping with fixed genes on whole-target Norman folds. |
| [genes_group_selectedGeneMaps.py](genes_group_selectedGeneMaps.py) | Permute the same 70 selected genes among seven ten-gene panels using shared gene ranks. |
