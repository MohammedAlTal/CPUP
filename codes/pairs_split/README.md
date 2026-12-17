# Frozen Norman split

Identify which perturbation pairs enter development and held-out evaluation.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/pairs_split/README.md) · [Analysis notebooks](../../books/pairs_split/README.md)

## Python modules

| File | Description |
| --- | --- |
| [pairs_split_assignPairPartitions.py](pairs_split_assignPairPartitions.py) | Shuffle sorted eligible pair keys into held-out test pairs and five development folds. |
| [pairs_split_freezePairSplit.py](pairs_split_freezePairSplit.py) | Verify the Norman inputs and publish the immutable pair assignments and target-coverage figure. |
| [pairs_split_measurePairPartition.py](pairs_split_measurePairPartition.py) | Verify the release and use only the selected pair and control cells to measure four RNA responses. |
| [pairs_split_normanPairSplit.py](pairs_split_normanPairSplit.py) | Use guide metadata and whole-cell library totals to select, partition and summarize Norman gene pairs. |
| [pairs_split_pairSplitCli.py](pairs_split_pairSplitCli.py) | Read the GEO cache and output paths and freeze the Norman pair split. |
