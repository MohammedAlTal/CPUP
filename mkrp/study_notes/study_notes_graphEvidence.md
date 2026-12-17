# What we can claim about novelty and benchmarks

**Correction improved over addition in two screens.** [Separate benchmark replays](../score_notes/score_notes_replicationReview.md) show that fitting the sum alone accounts for much of the improvement. Our method contribution is the way we use repeated samples of the parent cells to determine how much correction to apply. The graph experiment asks a separate question. If we give a predictor information about a second program, does choosing that program by its measured relationships help more than an arbitrary choice?

## How good are the results?

On the 27 previously held-out Norman pairs, the mean absolute error across four programs was 0.6871 for addition, 0.6127 for calibrated addition, 0.5853 for ridge, 0.5943 for the ordinary ensemble and 0.5904 for the repeatability-penalized ensemble. Errors use each program's single-response RMS as its unit. [Frozen scores](../../stats/model_tests/model_tests_modelMetrics.csv) · [Paired comparisons](../../stats/model_tests/model_tests_pairedComparisons.csv)

- Ridge reduced error by **14.8%** relative to addition. Much of the improvement was already available from calibrating the parent sum.
- The penalized ensemble reduced error by **14.1%** relative to addition. Turning on the penalty itself reduced error by **0.66%** relative to the ordinary ensemble. The paired 95% range for that last gain was −0.0024 to +0.0100 in standardized units. The evidence for extra predictive value from the penalty is weak.
- Prediction accuracy and relationship recovery can diverge. On these 27 pairs the measured glycolysis–erythroid rank correlation was −0.671. The penalized forecast gave −0.087. This is a useful example of a property the prediction loss does not directly reward. [All six relationships](../score_notes/score_notes_v1Relationships.md)

Later graph comparisons use the 104 development pairs. These experiments can inform the design of a replication. The 27 v1 pairs have already informed interpretation, so a new independent performance claim needs fresh evidence.

## What came from the lab?

[Zhang and colleagues' SHERLOCK preprint](https://pubmed.ncbi.nlm.nih.gov/42818046/) and the [Azizi lab's Norman tutorial](https://azizilabsherlock.readthedocs.io/en/latest/tutorials/combinatorial_perturbations.html) provide the closest lab precedent. SHERLOCK composes learned latent shifts for two parents, permits an interaction, and decodes the result into gene expression. The tutorial samples 20% per interaction class, rounding up to 22 of 88 labeled pairs, and evaluates decoded effects in gene space.

We adopted the question of predicting a combination from known parents and interpreting perturbation responses through programs. We fit a correction to measured RNA shifts. Separately, we trained ridge readouts of PCA and frozen scGPT to recover UCell scores from observed single-activation cells. We [replayed the lab’s split and endpoint](../score_notes/score_notes_benchmarkEligibility.md) using the published run summaries. We did not fit SHERLOCK, reuse its decoder or infer causal program edges. [Our readout design](../embed_notes/embed_notes_scoreTargets.md) · [Marker removal results](../embed_notes/embed_notes_maskingResults.md)

## What is original enough to defend?

| Project choice | Closest precedent and remaining contribution |
|---|---|
| Learn a program-specific blend that penalizes disagreement between forecasts from disjoint parent-cell halves | [Consistency regularization](https://arxiv.org/abs/1610.02242) has a long history. The [GrnPFN preprint](https://arxiv.org/html/2611.14559v1) separates cell samples to avoid shared measurement noise. Our specific adaptation uses repeated half-sample disagreement inside the blend objective and tests its incremental value by setting its coefficient to zero. [Objective](../model_notes/model_notes_repeatabilityPenalty.md) |
| Allow uncertainty to vary by pair | We propagated parent measurement noise through the fitted forecast and estimated double measurement variance under a planned cell count. This changes a concrete model assumption. The clearest finding was poor coverage at low cell counts, with similar overall point errors. [Experiment](../score_notes/score_notes_varianceResults.md) |
| Select predictors from a program network | [GEARS](https://www.nature.com/articles/s41587-023-01905-6) and [TxPert](https://www.nature.com/articles/s41587-026-03113-4) already use graphs for perturbation prediction. [SCCVAE](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1013194) includes a random-graph control. Here the nodes are measured RNA programs. Comparing selected neighbors with equal-sized random choices, own-program features and all programs tests the value of a specific selection rule. A correlation edge alone cannot establish activation or inhibition. |

The [graph experiment](../score_notes/score_notes_graphResults.md) adds a specific way to measure uncertainty in feature selection. Each cell resample votes for a neighbor. Its vote share weights a component forecast. The equal-weight comparison tests whether those votes help. The observed point error favored equal weighting.

This is a defensible course-level method extension with explicit controls. The reviewed work does not establish priority for the exact objective. The [Wessels replication](../score_notes/score_notes_wesselsReplication.md) supports the forecasting procedure. The penalty had almost no room to improve on the ordinary ensemble, which assigned nearly all weight to ridge.

## Did we beat a published benchmark?

**On one published gene-level task, our gene-wise adaptation had the lowest mean L2 among ten entries.** We reproduced the [published reference scores and interaction curves](../score_notes/score_notes_publishedBenchmark.md). Profile correlation was effectively tied with addition. The original four-program score has no direct ranking against those gene-level results.

On a separate [SHERLOCK comparison](../score_notes/score_notes_benchmarkEligibility.md), the local correction scored above the lab’s five reported runs. The lab’s per-pair predictions were unavailable. All these comparisons reuse Norman pairs. They do not establish method superiority across screens. [Scorecard and calibration controls](../score_notes/score_notes_replicationReview.md)

[Project map](../README.md) · [Related work](study_notes_relatedWork.md) · [Current decisions](study_notes_expansionDecisions.md)
