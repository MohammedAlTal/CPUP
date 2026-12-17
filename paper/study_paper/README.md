# Revised course report

The authors’ revised BMEN4480 manuscript presents the rationale, principal results and limitations.

[Supplementary appendix (S1–S11)](../suppl_notes/suppl_notes_appendix.md) · [Report and supporting materials](../README.md) · [Repository guide](../../README.md)

## Documents

| File | Description |
| --- | --- |
| [study_paper_report.md](study_paper_report.md) | Current report with the expanded Figure 3 and benchmark comparisons. |
| [study_paper_transcription.md](study_paper_transcription.md) | Transcription of the earlier reviewed report with its original three figures and captions. The repository link points to the public release. |
| [study_paper_report.pdf](study_paper_report.pdf) | PDF edition of the current Markdown report, including the expanded network in Figure 3 and benchmark results in Figure 4. |

The original illustrations embedded in the transcription are [Figure 1](study_paper_figureOne.png), [Figure 2](study_paper_figureTwo.png) and [Figure 3](study_paper_figureThree.png).

## Expanded Figure 3

![The same ten cell programs in measured RNA and model forecasts, with each edge labeled by its correlation across 27 paired activations.](study_paper_expandedNetwork.png)

**Figure 3.** Measured RNA (left) and repeatability-penalized ensemble forecasts (right) for the same 27 held-out Norman gene pairs. Each edge gives the Spearman correlation between two program scores across the 27 perturbations. Solid blue lines indicate that the scores tend to rise or fall together. Dashed red lines indicate that they move in opposite directions. Line width shows correlation magnitude. The model captured the positive association between respiratory complexes I and V (measured 0.94, predicted 0.88), but underestimated the opposing responses of glycolysis and erythroid output (−0.67 and −0.09).

The display keeps the original four programs and their six edges. Six additional programs represent respiration, ribosome biogenesis and translation, and protein folding and degradation. The three within-group links show the relationships within those pairs. Each added program also connects to one original program. Those six links maximize the sum of absolute measured correlations on the 104 development pairs, subject to each original having one or two new neighbors and the two programs in each group connecting to different originals. Both graphs show the same 15 edges. An omitted edge can have a nonzero correlation. [All 561 correlations among the 34 available programs](study_paper_expandedEdges.csv)

This retrospective expansion reuses the original 27 pairs. Two of the 32 programs in the expanded archive also appeared in the original four. Their measured and predicted scores agree across releases to within rounding. These correlations describe how RNA responses vary across perturbations. Establishing a regulatory direction would require a separate experiment. [Original four-program results](../../stats/model_tests/model_tests_predictionsAndOutcomes.csv) · [Frozen expanded forecasts](../../stats/class_model/class_model_normanFrozenCommon.csv.gz) · [Expanded measurements and forecasts](../../stats/class_model/class_model_normanHistoricalCommon.csv.gz) · [Vector figure](study_paper_expandedNetwork.svg)

To redraw the network from the repository root, run `python codes/study_plots/study_plots_expandedRelationships.py`. The script reads the released program scores and regenerates the figure and correlation table.

## Program benchmark

Figure 4 shows the mean 32-program error for our two models, addition and Geneformer on the five Ahlmann-Eltze splits. The ranking table includes all eleven methods. The second panel compares our gene-wise ridge, addition and SHERLOCK by their pooled gene-level correlations on the lab’s 22 held-out pairs. [Benchmark figure](study_paper_programBenchmarks.png) · [Vector figure](study_paper_programBenchmarks.svg) · [Ranked scores](../../stats/bench_score/bench_score_programRanking.csv) · [SHERLOCK coverage](../../stats/bench_sherl/bench_sherl_programCoverage.csv)
