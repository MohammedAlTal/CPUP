# Cross-screen transfer comparison

Compare transfer from Norman to Wessels and from Wessels to Norman.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/trans_score/README.md) · [Analysis notebooks](../../books/trans_score/README.md)

## Python modules

| File | Description |
| --- | --- |
| [trans_score_attachDestination.py](trans_score_attachDestination.py) | Join independent forecast files to one fixed destination evaluation and verify the RNA and additive references. |
| [trans_score_package.py](trans_score_package.py) | Python package initializer. |
| [trans_score_plotTransfer.py](trans_score_plotTransfer.py) | Plot measured-panel gains and the destination-training comparison for both transfer directions. |
| [trans_score_reviewTransfer.py](trans_score_reviewTransfer.py) | Score frozen Norman–Wessels transfer predictions against untreated evaluation files. |
| [trans_score_transferContrasts.py](trans_score_transferContrasts.py) | Compare the two panels against parent-only, local training, and addition on paired destination outcomes. |
| [trans_score_transferPairLosses.py](trans_score_transferPairLosses.py) | Average scaled errors across the two disjoint cell views and hidden programs within each biological pair. |
