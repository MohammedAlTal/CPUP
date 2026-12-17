# Manuscript and publication figures

Python code for the Norman forecast and representation figures, including the expanded measured-versus-predicted network.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/study_plots/README.md) · [Analysis notebooks](../../books/study_plots/README.md)

## Python modules

| File | Description |
| --- | --- |
| [study_plots_expandedCorrelations.py](study_plots_expandedCorrelations.py) | Align frozen forecasts and measured shifts by Norman pair and compute correlations and display membership. |
| [study_plots_expandedRelationships.py](study_plots_expandedRelationships.py) | Draw the same program network for measured RNA and penalized ensemble forecasts. |
| [study_plots_plotDepartureAnchor.py](study_plots_plotDepartureAnchor.py) | Show the original four measured programs and the technical resampling range for every link. |
| [study_plots_plotDepartureArrays.py](study_plots_plotDepartureArrays.py) | Contrast within-orientation networks with crossed correlations and true diagonal agreement. |
| [study_plots_plotDepartureEvidence.py](study_plots_plotDepartureEvidence.py) | Separate the recovered event counts from network forecast error and node accuracy. |
| [study_plots_plotDepartureNetwork.py](study_plots_plotDepartureNetwork.py) | Label the same four descriptive edges in both screens and show their independent checks. |
| [study_plots_plotDevelopmentAdditionExamples.py](study_plots_plotDevelopmentAdditionExamples.py) | Compare measured and additive scores for named development pairs selected by their overall errors. |
| [study_plots_plotDevelopmentAdditionMetrics.py](study_plots_plotDevelopmentAdditionMetrics.py) | Draw labeled mean absolute errors by program in native units and on the fixed single-response scales. |
| [study_plots_plotErrorNorman.py](study_plots_plotErrorNorman.py) | Contrast the original associations and estimated repeatable component for all six Norman links. |
| [study_plots_plotErrorScores.py](study_plots_plotErrorScores.py) | Compare the held-out error of every method with the repeatability of its edge ordering. |
| [study_plots_plotErrorSubtraction.py](study_plots_plotErrorSubtraction.py) | Show how reusing the same subtracted singles changes apparent agreement in each program. |
| [study_plots_plotGraphCells.py](study_plots_plotGraphCells.py) | Display sampled single-cell counts beside the full-cohort shifts for DUSP9 and SNAI1. |
| [study_plots_plotGraphNetwork.py](study_plots_plotGraphNetwork.py) | Draw a planar four-program network with identical node positions and signed edge scales. |
| [study_plots_plotGraphNetworks.py](study_plots_plotGraphNetworks.py) | Compare measured co-response with four paired estimates on a common set of interventions. |
| [study_plots_plotGraphSelection.py](study_plots_plotGraphSelection.py) | Compare training-only neighbor choices and resampling support with held-out errors by fixed neighbor. |
| [study_plots_plotInteractionRecall.py](study_plots_plotInteractionRecall.py) | Show the published interaction retrieval task with the actual fraction recovered beside rank. |
| [study_plots_plotMarkerCoverage.py](study_plots_plotMarkerCoverage.py) | Count candidate classifications by panel and show four named genes at the expression thresholds. |
| [study_plots_plotMarkerInfluence.py](study_plots_plotMarkerInfluence.py) | Show rank agreement, the number of reversals and the largest named reversal for each omitted gene. |
| [study_plots_plotMarkerProgramContext.py](study_plots_plotMarkerProgramContext.py) | Draw a labeled marker-by-program map of signed correlations across single activations. |
| [study_plots_plotNormanEvidence.py](study_plots_plotNormanEvidence.py) | Separate evidence for six RNA correlations from a published genetic interaction. |
| [study_plots_plotPairSplitTargets.py](study_plots_plotPairSplitTargets.py) | Group target names by split membership and label the number of pairs containing each target. |
| [study_plots_plotPanelMembership.py](study_plots_plotPanelMembership.py) | Draw the approved program-to-marker links and list each marker's numerical score weight. |
| [study_plots_plotParentHalfResiduals.py](study_plots_plotParentHalfResiduals.py) | Plot same- and opposite-half rank agreement and the range of their paired differences. |
| [study_plots_plotParentHalfTraining.py](study_plots_plotParentHalfTraining.py) | Pair labeled forecast errors with the signed error gaps and pair-bootstrap ranges. |
| [study_plots_plotProgramCoResponse.py](study_plots_plotProgramCoResponse.py) | Draw each signed rank correlation between the focal program and a named primary peer. |
| [study_plots_plotPublicationPairForecasts.py](study_plots_plotPublicationPairForecasts.py) | Plot frozen test errors, development split-half disagreement and the paired penalty comparison. |
| [study_plots_plotPublicationPairRelationships.py](study_plots_plotPublicationPairRelationships.py) | Compare the six pair-level correlations and count the glycolytic and erythroid rank combinations. |
| [study_plots_plotPublicationProgramNetworks.py](study_plots_plotPublicationProgramNetworks.py) | Draw all six RNA and readout correlations with shared node positions and edge scales. |
| [study_plots_plotPublicationProgramProfile.py](study_plots_plotPublicationProgramProfile.py) | Show named target contrasts, all three partner correlations and the held-out error distribution. |
| [study_plots_plotReplicationEdges.py](study_plots_plotReplicationEdges.py) | Compare the measured and forecast rank correlations on a common signed scale. |
| [study_plots_plotReplicationShift.py](study_plots_plotReplicationShift.py) | Display the distribution of each pair's gain and the stability of graph selection. |
| [study_plots_plotSingleResponseHeatmap.py](study_plots_plotSingleResponseHeatmap.py) | Display all primary program scores on a common symmetric scale in alphabetical target order. |
| [study_plots_plotSplitHalfRepeatability.py](study_plots_plotSplitHalfRepeatability.py) | Label each panel's median and split range and compare two halves for alphabetically sampled targets. |
| [study_plots_publicationFiguresCli.py](study_plots_publicationFiguresCli.py) | Read the release location and export the course figures from its frozen tables. |
| [study_plots_publicationNetworkStyle.py](study_plots_publicationNetworkStyle.py) | Colors and labels shared by the program relationship and target profile figures. |
| [study_plots_renderPanelReview.py](study_plots_renderPanelReview.py) | Render the program decisions and supporting marker measurements into a review table. |
| [study_plots_renderPublicationFigures.py](study_plots_renderPublicationFigures.py) | Verify the archived tables and export seven figures as print, screen and editable artwork. |
| [study_plots_renderSingleResponseFigures.py](study_plots_renderSingleResponseFigures.py) | Render the five measurement figures as high-resolution PNG and editable SVG files. |
