# How repeatably do the K562 panels measure a single activation?

Erythroid output and glycolytic enzyme RNA gave the most consistent rankings of single-gene activations. G1/S was the least repeatable of the four primary endpoints, even though each of its markers passed the baseline expression thresholds in all eight lanes. This difference matters for the pair experiment because every pair forecast will use two measured single responses. [Panel decision](panel_notes_panelDecision.md) · [Full response table](../../stats/genes_shift/genes_shift_responses.csv)

## Ranking the same 105 activations in disjoint cell halves

Each split divides 47,269 single-activation cells within target and technical lane. It separately divides 2,425 S controls within control construct and lane. Each half gets its own reference. The correlation compares the target rankings from the two halves. The range gives the smallest and largest correlation over ten seeds. These repeated splits estimate cell-sampling repeatability within the Norman experiment. Generalization to another culture or screen requires independent data. [Split procedure](panel_notes_measurementRepeatability.md) · [Every split and target score](../../stats/genes_shift/genes_shift_halfScores.csv)

| Endpoint | Role | Median Spearman ρ | Range over ten splits | Full-score range across targets (log₂ units) |
|---|---|---:|---:|---:|
| Erythroid output | Primary | 0.963 | 0.956–0.972 | −0.917 to +1.838 |
| Glycolytic and lactate enzymes | Primary | 0.927 | 0.857–0.945 | −0.566 to +0.188 |
| MHC-I assembly and loading | Primary | 0.675 | 0.624–0.775 | −1.191 to +2.092 |
| G1/S replication | Primary | 0.590 | 0.544–0.671 | −0.906 to +0.189 |
| Cytokine components and feedback | Exploratory | 0.682 | 0.617–0.761 | −0.635 to +0.900 |

Every target contributed cells to both halves in every split. All 50 correlations were defined. The four primary endpoints remain in the next analysis with their signed-off roles. The observed range of responses and the repeatability of their rankings describe different properties. For example, the comparatively narrow glycolytic score range still supports a highly repeatable ordering. [Per-split correlations](../../stats/genes_shift/genes_shift_repeatabilityBySeed.csv) · [Metric summary](../../stats/genes_shift/genes_shift_repeatability.csv)

![Median rank repeatability by panel and paired G1/S scores for six named activations](../../stats/genes_shift/genes_shift_figuresSplitHalfRepeatability.png)

In the paired bars, each row names an activated gene and shows the two independently measured G1/S scores for seed 4500. Six examples span the alphabetically ordered list of targets. The reported correlation of 0.630 uses all 105 activations in that split. [Half scores for every target and seed](../../stats/genes_shift/genes_shift_halfScores.csv)

## What changes when a marker is omitted?

Each of the three four-marker panels has 420 comparisons, one for each omitted marker and target. A reversal requires strictly opposite signs for the full four-marker mean and the remaining three-marker mean. A target can reverse under more than one omission. [All omission comparisons](../../stats/genes_shift/genes_shift_markerOmissions.csv) · [Summary by marker](../../stats/genes_shift/genes_shift_omissionSummary.csv)

| Panel | Reversals / 420 comparisons | Unique targets affected / 105 | Largest absolute full score among reversals | Example at that maximum, full → reduced |
|---|---:|---:|---:|---|
| G1/S replication | 38 | 29 | 0.074 | HOXA13, omit MCM2, −0.074 → +0.071 |
| MHC-I assembly and loading | 49 | 41 | 0.194 | SET, omit TAPBP, +0.194 → −0.142 |
| Erythroid output | 14 | 12 | 0.464 | SNAI1, omit ALAS2, +0.464 → −0.019 |

The SNAI1 example illustrates why a repeatable panel needs a marker-level view. Among 372 SNAI1-activation cells, ALAS2 shifted +1.912 log₂ units, GYPA −0.087, SLC25A37 +0.251 and ANK1 −0.220 relative to lane-matched controls. Removing ALAS2 leaves the other three close to zero on average. The data support a strong ALAS2 RNA response in this example. A claim that the whole erythroid program rose together would overstate the agreement. This example was chosen after inspecting the omission diagnostics. [Measured gene effects](../../stats/genes_shift/genes_shift_markerEffects.csv)

## Figure guide

| Figure | How to read it | Underlying values |
|---|---|---|
| [Panel membership diagram](../../stats/genes_shift/genes_shift_figuresPanelMembership.svg) | Follow the spokes from each program to its named transcripts. The key gives each gene’s weight in the score. | [Panel definitions](../../input/panel_k562s/panel_k562s_panels.json) |
| [Control marker coverage](../../stats/genes_shift/genes_shift_figuresMarkerCoverage.svg) | Each stacked bar accounts for the original candidates in one set. The four named gene examples show pooled detection, CPM, lanes passing both cutoffs and the resulting role. | [All 57 genes](../../input/panel_k562s/panel_k562s_markerDecisions.csv) |
| [Single-activation heatmap](../../stats/genes_shift/genes_shift_figuresSingleResponses.svg) | Read across a named activation to compare four program scores. Blue indicates lower RNA abundance and red indicates higher abundance relative to matched controls. | [Single-target scores](../../stats/genes_shift/genes_shift_responses.csv) |
| [Split-half repeatability](../../stats/genes_shift/genes_shift_figuresSplitHalfRepeatability.svg) | The named median bars summarize the ten correlations for each panel. The paired bars show the signed scores behind the G1/S comparison for six example targets. | [Correlations per seed](../../stats/genes_shift/genes_shift_repeatabilityBySeed.csv) · [All target comparisons](../../stats/genes_shift/genes_shift_halfScores.csv) |
| [Marker influence](../../stats/genes_shift/genes_shift_figuresMarkerInfluence.svg) | For each omitted gene, read the reversal count out of 105. The example columns name the reversing target with the largest absolute full score and show its scores before and after omission. | [All target–omission comparisons](../../stats/genes_shift/genes_shift_markerOmissions.csv) |

The membership diagram documents how markers enter a score. For the question of which programs respond together, open the separate plot for the program of interest. Each network edge uses the scores across the same 105 single activations. [Program correlation figures](panel_notes_programCorrelations.md) · [Measurement reproduction and file guide](../usage_notes/usage_notes_singleResponseEntryPoints.md) · [Draft map](../README.md)
