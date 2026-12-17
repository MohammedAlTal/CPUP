# Reproducibility of program departures

Rank the 32 shared Norman programs by agreement across independent cell halves.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/assay_split/README.md) · [Analysis notebooks](../../books/assay_split/README.md)

## Python modules

| File | Description |
| --- | --- |
| [assay_split_auditParentHalfResiduals.py](assay_split_auditParentHalfResiduals.py) | Fit held-out half-based corrections and compare each against both parent-sum residuals. |
| [assay_split_candidateChecks.py](assay_split_candidateChecks.py) | Test the original signed nomination across all four measurements and report the weakest margin in each half. |
| [assay_split_crossedEdges.py](assay_split_crossedEdges.py) | Correlate A-to-B ranks across matched gene pairs in both directions for every program pair. |
| [assay_split_experimentNetworks.py](assay_split_experimentNetworks.py) | Measure and compare program associations across the Norman development experiments. |
| [assay_split_fitParentHalfTraining.py](assay_split_fitParentHalfTraining.py) | Refit both residual definitions and feature widths without any held-out double labels. |
| [assay_split_halfDirections.py](assay_split_halfDirections.py) | Classify each half using the original thresholds and its own other-fold measurement thresholds. |
| [assay_split_halfInputReceipts.py](assay_split_halfInputReceipts.py) | Verify frozen marker membership, normalization and original split-cell archives. |
| [assay_split_measureHalfResiduals.py](assay_split_measureHalfResiduals.py) | Measure four signed Norman program residuals per half for the ten frozen random partitions. |
| [assay_split_networkParentCheck.py](assay_split_networkParentCheck.py) | Audit split-cell program links with SciPy and omit each perturbation parent in turn. |
| [assay_split_networkProgramPositions.py](assay_split_networkProgramPositions.py) | Use shared label positions for the eight displayed Norman network views. |
| [assay_split_networkView.py](assay_split_networkView.py) | Mark supported disjoint-marker links and preserve the evidence for every tested link. |
| [assay_split_package.py](assay_split_package.py) | Reproducibility of frozen Norman RNA departures in disjoint cell subsets. |
| [assay_split_parentHalfResidualCli.py](assay_split_parentHalfResidualCli.py) | Check frozen development inputs and export the parent-half residual comparisons. |
| [assay_split_parentHalfTrainingCli.py](assay_split_parentHalfTrainingCli.py) | Check the development inputs, refit all matched comparisons and publish the review files. |
| [assay_split_parentOmissionRanks.py](assay_split_parentOmissionRanks.py) | Check how much the measured program ranks depend on pairs containing each perturbation parent. |
| [assay_split_partitionCells.py](assay_split_partitionCells.py) | Encode ten lane-stratified half assignments in ten bits and verify the original split. |
| [assay_split_plotExperimentNetworks.py](assay_split_plotExperimentNetworks.py) | Plot crossed-half RNA-program associations for five Norman development experiments. |
| [assay_split_plotProgramRanking.py](assay_split_plotProgramRanking.py) | Plot the full Norman RNA-program ranking and the status of the nominated departures. |
| [assay_split_programLabels.py](assay_split_programLabels.py) | Short display names for the 32 frozen primary RNA programs. |
| [assay_split_programRanks.py](assay_split_programRanks.py) | Rank by confirmed responses per eligible pair and retain ties and zero-count programs. |
| [assay_split_rankPrograms.py](assay_split_rankPrograms.py) | Adjudicate 192 scale-persistent Norman development responses and rank 32 frozen RNA programs. |
| [assay_split_reciprocalDiscovery.py](assay_split_reciprocalDiscovery.py) | Discover same-direction large effects in either half and test the other across all eligible responses. |
| [assay_split_reviewInputs.py](assay_split_reviewInputs.py) | Verify the frozen records, reconstruct the nominations, and align every split to those same 104 pairs. |
| [assay_split_scoreCellHalf.py](assay_split_scoreCellHalf.py) | Recompute primary marker forecasts and put all four residuals in frozen full-single units. |
| [assay_split_splitResponseRepeatability.py](assay_split_splitResponseRepeatability.py) | Split cells and controls within strata for ten seeds and correlate the two rankings across targets. |
