# Pairs within Mediator

Compare ribosome-biogenesis responses across knockdowns of Mediator subunits.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/media_pairs/README.md) · [Analysis notebooks](../../books/media_pairs/README.md)

## Python modules

| File | Description |
| --- | --- |
| [media_pairs_compare.py](media_pairs_compare.py) | Compare the Wessels ribosome-biogenesis response across all assayed Mediator pairs. |
| [media_pairs_cutoffRatios.py](media_pairs_cutoffRatios.py) | Compare each signed residual with its matched cutoff and retain both directional extremes. |
| [media_pairs_frozenInputs.py](media_pairs_frozenInputs.py) | Verify the analysis design, guide metadata and original Wessels measurement receipts. |
| [media_pairs_guideInventory.py](media_pairs_guideInventory.py) | Count both ordered arrays for each Mediator pair using only Wessels observation metadata. |
| [media_pairs_measurementViews.py](media_pairs_measurementViews.py) | Recover all pooled, mixed-half and reciprocal-guide measurements for this panel and tested pairs. |
| [media_pairs_package.py](media_pairs_package.py) | Compare the frozen Wessels ribosome-biogenesis response across Mediator pairs. |
| [media_pairs_pairInventory.py](media_pairs_pairInventory.py) | Join every assayed Mediator combination to its parent, pooled and reciprocal-guide support. |
| [media_pairs_plotRibosomeOrders.py](media_pairs_plotRibosomeOrders.py) | Compare Wessels ribosome-biogenesis RNA across both physical guide orders. |
| [media_pairs_resolvePairSupport.py](media_pairs_resolvePairSupport.py) | Verify assayed pairs against cell counts, eligible parents and frozen Wessels fold assignments. |
| [media_pairs_saveComparison.py](media_pairs_saveComparison.py) | Write the score tables with a receipt of their frozen inputs and output digests. |
| [media_pairs_summarizePairs.py](media_pairs_summarizePairs.py) | Count concordant views in each direction and distinguish failures from untested comparisons. |
| [media_pairs_verifySpecificity.py](media_pairs_verifySpecificity.py) | Independently audit the Mediator comparison against archived Wessels measurements. |
