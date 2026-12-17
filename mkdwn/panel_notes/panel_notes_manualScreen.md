# Which Norman panels are ready for review?

Keep the four v1 endpoints for the training comparison. The two six-gene proposals pass coverage, but their repeatability gives little reason to promote them. Review the broader G2/M and unfolded protein response lists alongside them. Their greater size and shared genes complicate any claim that one biological definition is better.

![Norman panel repeatability across single activations](../../stats/panel_atlas/panel_atlas_normanRepeatability.png)

[Editable figure](../../stats/panel_atlas/panel_atlas_normanRepeatability.svg) · [Per-panel scores, omissions and redundancy](../../stats/panel_atlas/panel_atlas_normanScreen.csv) · [Matched sets](../../stats/panel_atlas/panel_atlas_candidateReference.csv)

## What the registry establishes

The manual lists in the HTML agree with the CSV on marker counts and pass status for all 140 tested entries. All seven original Norman sets match exactly. Four were primary, one exploratory and two descriptive. A passing registry flag cannot establish a common biological direction for the two descriptive sets. Chunni should review the source and sign of each manual marker, including the eight passing Norman lists with individual gene warnings. [Original roles and flags](../../stats/panel_atlas/panel_atlas_v1Correspondence.csv)

The CSV marks 193 of 753 Norman, 150 of 824 Wessels and 197 of 782 ComboSciPlex rows usable. The recorded flags include responsiveness and agreement between **groups of genes** across 236, 183 and 31 conditions respectively. Those counts exceed the single-perturbation counts in each context. The flag can therefore select on double responses. Removing response flags alone admits six additional Norman, one Wessels and 22 ComboSciPlex rows, all CollecTRI. For Norman manual panels the same 40 pass either way. ComboSciPlex has an empty lane statistic throughout. Reproducing the original checks requires the validation code and condition lists. [Counts by cohort and family](../../stats/panel_atlas/panel_atlas_familyCounts.csv)

Among the 193 passing Norman panels, 6,874 of 18,528 pairs share a gene. CollecTRI supplies separate activated and repressed target sets. Only six Norman TFs have both directions among passing sets. Preserve each direction as a separate transcript readout. Calling either readout TF activity requires a justified signed model. [Overlap and sign counts](../../stats/panel_atlas/panel_atlas_overlapAndSigns.csv)

## What we measured independently

We screened all 753 Norman lists regardless of their flags, plus both proposals. We used the archived GSE133344 matrix and only the 47,269 single-activation cells and 2,425 S controls. The registry's 9,702 controls include 2,427 from an excluded construct. The remaining 7,275 split equally into S, D and T. [Control definition](../assay_notes/assay_notes_interventionsAndControls.md)

We intersected each supplied list with 9,409 unique, non-target symbols meeting 1 CPM and 5% detection in S. This checks retained members only. Recovering genes excluded upstream would require the starting lists. Of 753 sets, 163 lost at least one marker and eight CollecTRI sets fell below four. All 51 manual lists remained scorable. The sole manual change was 10 to nine markers for the erythroid membrane and cytoskeleton list.

Each diagnostic averages lane-matched gene log₂ shifts across retained markers. We split **cells** within target or control construct and lane for seeds 4500–4509 and correlated the rankings of 105 singles between halves. The four primary panels reproduced all 420 full scores and 8,400 half scores within 5 × 10⁻¹⁵. The table also reports the worst rank agreement and largest count of sign reversals after omitting one marker, and the strongest absolute whole-score correlation with another list. The ten splits reuse cells. Co-response lists were learned on these same targets and NMF used a broader control pool. Their ranks describe in-sample behavior. [Scoring](panel_notes_responseScoring.md) · [Audit receipt](../../stats/panel_atlas/panel_atlas_registryAudit.json)

The MHC-I loading panel receives a dominance and control-coherence flag. B2M supplies about 92.5% of its pooled S-control CPM. The v1 score assigns each gene one quarter of the log-shift average. Omitting B2M preserves rank correlation of 0.980, with 4 of 105 signs changing. Keep the flag visible when interpreting the transcript score. [Marker omissions](../../stats/genes_shift/genes_shift_omissionSummary.csv)

## Two proposed panels

| Proposal | Median cell-half ρ | Matched median (5th–95th percentiles) | Matched sets at least as repeatable | Broader manual set | Whole-score ρ with broader set |
| --- | ---: | ---: | ---: | --- | ---: |
| Late cell cycle | 0.403 | 0.630 (0.454–0.797) | 485/500 | G2/M, 49 genes | 0.862 |
| ER folding | 0.471 | 0.381 (0.228–0.591) | 116/500 | Unfolded protein response, 20 genes | 0.817 |

Each reference set replaces each proposal gene with one of its 50 nearest neighbors by S-control log₂ CPM, sampled without replacement within the set. We excluded the 21 primary markers and both proposals and used seed 4520. These comparisons show how much ranking agreement occurs with randomly chosen abundance-matched genes. [Candidate biology](panel_notes_expansionCandidates.md)

## Reproduction

Use the project PCA dependencies for SciPy. Run from the project root with Chunni’s registry and context HTML in their original locations. Use `--registry`, `--context` and `--norman-dir` to supply different paths. The command verifies and reuses cached GEO files or downloads them when needed.

```sh
PYTHONPATH=src python -m cdse_panel.panel_registry_cli
```

[Project map](../README.md)
