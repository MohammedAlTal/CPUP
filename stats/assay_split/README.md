# Reproducibility of program departures

Rank the 32 shared Norman programs by agreement across independent cell halves.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/assay_split/README.md) · [Analysis notebooks](../../books/assay_split/README.md)

## Tables

| File | Description |
| --- | --- |
| [assay_split_candidateAdjudications.csv](assay_split_candidateAdjudications.csv) | Candidate adjudications. Fields include `pair_id`, `program_id`, `endpoint_label`, `direction`. |
| [assay_split_candidateSeedChecks.csv.gz](assay_split_candidateSeedChecks.csv.gz) | Candidate seed checks. Fields include `seed`, `program_id`, `pair_id`, `development_fold`. |
| [assay_split_confirmedResponses.csv](assay_split_confirmedResponses.csv) | Confirmed responses. Fields include `pair_id`, `program_id`, `endpoint_label`, `direction`. |
| [assay_split_halfCutoffs.csv.gz](assay_split_halfCutoffs.csv.gz) | Half cutoffs. Fields include `seed`, `half`, `program_id`, `half_log_on_log_cutoff`. |
| [assay_split_halfMeasurements.csv.gz](assay_split_halfMeasurements.csv.gz) | Half measurements. Fields include `pair_id`, `program_id`, `development_fold`, `seed`. |
| [assay_split_halfResiduals.csv.gz](assay_split_halfResiduals.csv.gz) | Half residuals. Fields include `pair_id`, `program_id`, `development_fold`, `seed`. |
| [assay_split_networksCrossedCorrelations.csv.gz](assay_split_networksCrossedCorrelations.csv.gz) | Crossed correlations. Fields include `program_a`, `program_b`, `rho_ab`, `rho_ba`. |
| [assay_split_networksFiguresDisplayedNetworkEdges.csv](assay_split_networksFiguresDisplayedNetworkEdges.csv) | Displayed network edges. Fields include `program_a`, `program_b`, `display_rank`, `rho_ab`. |
| [assay_split_networksFiguresNetworkNodeKey.csv](assay_split_networksFiguresNetworkNodeKey.csv) | Network node key. Fields include `program_id`, `endpoint_label`, `short_label`, `x`. |
| [assay_split_networksNetworkEdges.csv](assay_split_networksNetworkEdges.csv) | Network edges. Fields include `program_a`, `program_b`, `rho_ab`, `rho_ba`. |
| [assay_split_networksNetworkParentCheck.csv](assay_split_networksNetworkParentCheck.csv) | Network parent check. Fields include `program_a`, `program_b`, `label_a`, `label_b`. |
| [assay_split_parentOmissionRanks.csv](assay_split_parentOmissionRanks.csv) | Parent omission ranks. Fields include `program_id`, `omitted_parent`, `remaining_pairs`, `confirmed`. |
| [assay_split_programRanking.csv](assay_split_programRanking.csv) | Program ranking. Fields include `rank`, `program_id`, `endpoint_label`, `eligible_pairs`. |
| [assay_split_reciprocalCheck.csv](assay_split_reciprocalCheck.csv) | Reciprocal check. Fields include `discovery_half`, `confirmation_half`, `direction`, `eligible`. |
| [assay_split_seedProgramCounts.csv](assay_split_seedProgramCounts.csv) | Seed program counts. Fields include `seed`, `program_id`, `confirmed`, `half_cutoff_confirmed`. |

## Figures

| Figure | Formats |
| --- | --- |
| Program ranking | [PNG](assay_split_figuresProgramRanking.png) · [SVG](assay_split_figuresProgramRanking.svg) |
| Addition scales | [PNG](assay_split_networksFiguresAdditionScales.png) · [SVG](assay_split_networksFiguresAdditionScales.svg) |
| Direction errors | [PNG](assay_split_networksFiguresDirectionErrors.png) · [SVG](assay_split_networksFiguresDirectionErrors.svg) |
| Feature ablation | [PNG](assay_split_networksFiguresFeatureAblation.png) · [SVG](assay_split_networksFiguresFeatureAblation.svg) |
| Shallow tree | [PNG](assay_split_networksFiguresShallowTree.png) · [SVG](assay_split_networksFiguresShallowTree.svg) |
| Split cells | [PNG](assay_split_networksFiguresSplitCells.png) · [SVG](assay_split_networksFiguresSplitCells.svg) |

## Settings, records and references

| File | Description |
| --- | --- |
| [assay_split_halfManifest.json](assay_split_halfManifest.json) | Half manifest. Records the inputs, settings or checks saved for this calculation. |
| [assay_split_networksNetworkManifest.json](assay_split_networksNetworkManifest.json) | Network manifest. Records the inputs, settings or checks saved for this calculation. |
| [assay_split_rankingManifest.json](assay_split_rankingManifest.json) | Ranking manifest. Records the inputs, settings or checks saved for this calculation. |
