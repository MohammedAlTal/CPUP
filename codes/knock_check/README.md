# Shared-program knockdown replication

Check which Norman program relationships recur in Wessels.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/knock_check/README.md)

## Python modules

| File | Description |
| --- | --- |
| [knock_check_comparativeLinks.py](knock_check_comparativeLinks.py) | Compare the 29 signed reference links across the full cohort, matched subsets and guide orders. |
| [knock_check_comparativeRanks.py](knock_check_comparativeRanks.py) | Rank repeated Wessels responses using its own fold-specific effect sizes and retain every Norman program. |
| [knock_check_confirmResponses.py](knock_check_confirmResponses.py) | Adjudicate pooled nominations against both independently measured halves of each split. |
| [knock_check_crossedReplication.py](knock_check_crossedReplication.py) | Compute both crossed Spearman correlations for each frozen link and own-program agreement. |
| [knock_check_evaluate.py](knock_check_evaluate.py) | Compare the frozen Norman program ranks and signed links against Wessels knockdown. |
| [knock_check_knockdownCells.py](knock_check_knockdownCells.py) | Verify parent, pair and control identities and label the two ordered guides within each pair. |
| [knock_check_knockdownLanes.py](knock_check_knockdownLanes.py) | Sum marker and endogenous-library counts by condition and lane using the selected cells. |
| [knock_check_knockdownMarkerCounts.py](knock_check_knockdownMarkerCounts.py) | Resolve each frozen stable ID against GEO before extracting its original human RNA counts. |
| [knock_check_knockdownPartitions.py](knock_check_knockdownPartitions.py) | Score disjoint parent/control partitions and the fixed reversed guide arrays. |
| [knock_check_measureKnockdown.py](knock_check_measureKnockdown.py) | Measure Wessels pooled, disjoint-cell and ordered-guide departures for the 32 registered RNA programs. |
| [knock_check_measurementSources.py](knock_check_measurementSources.py) | Check the expression files, feature annotation, control assignments and panel identities. |
| [knock_check_networkLayout.py](knock_check_networkLayout.py) | Return matched coordinates, direct labels and biological groups for the two screen networks. |
| [knock_check_package.py](knock_check_package.py) | Python package initializer. |
| [knock_check_plotLinkEvidence.py](knock_check_plotLinkEvidence.py) | Display the eight Wessels reference-split correlations supporting or weakening each Norman link. |
| [knock_check_plotLinkReplication.py](knock_check_plotLinkReplication.py) | Draw the frozen Norman reference network and its Wessels repeats on one fixed node layout. |
| [knock_check_plotProgramLinkSummary.py](knock_check_plotProgramLinkSummary.py) | Draw each Norman association once and summarize replication in the Wessels screen. |
| [knock_check_plotRankComparison.py](knock_check_plotRankComparison.py) | Compare repeatable above- and below-addition responses across the 32 frozen RNA programs. |
| [knock_check_programLinkLayout.py](knock_check_programLinkLayout.py) | Manuscript coordinates in typographic points, with a separate corridor for each row label. |
| [knock_check_replicationDiagnostics.py](knock_check_replicationDiagnostics.py) | Check whether fitting the sum alone explains the gain from the three-feature correction. |
| [knock_check_replicationGallery.py](knock_check_replicationGallery.py) | Package the eight figures with keyboard navigation, source links and editable downloads. |
| [knock_check_replicationInputs.py](knock_check_replicationInputs.py) | Verify the frozen Norman reference, Wessels eligibility and complete measured designs before scoring. |
| [knock_check_replicationSumOnly.py](knock_check_replicationSumOnly.py) | Fit a ridge correction to the sum alone with one training-standardized slope per endpoint. |
| [knock_check_responseDirection.py](knock_check_responseDirection.py) | Label each response after comparing all four signed residuals to other-fold cutoffs. |
| [knock_check_verifyLinkReplication.py](knock_check_verifyLinkReplication.py) | Check the network comparisons directly with SciPy's Spearman correlations. |
| [knock_check_verifyPooledPair.py](knock_check_verifyPooledPair.py) | Independently check the first frozen Wessels pair against native raw-count measurements. |
| [knock_check_verifyRankReplication.py](knock_check_verifyRankReplication.py) | Independently verify the Wessels rank numerator and denominator program by program. |
