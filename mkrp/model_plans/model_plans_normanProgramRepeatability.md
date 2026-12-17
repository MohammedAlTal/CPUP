# Which Norman program responses repeat in separate cells?

Of 192 pair–program responses previously found above or below both additive expectations, **79 cleared the original magnitude cutoffs again in both cell halves** (41.1%). They span 30 of the 104 development pairs and 29 of the 32 primary RNA programs. The double exceeded the additive expectation in 53 cases and fell below it in 26. These directions refer to the expected RNA level for that pair. A program can be above expectation while staying close to its control level. [All 192 decisions](../../stats/assay_split/assay_split_candidateAdjudications.csv) · [79 repeated responses](../../stats/assay_split/assay_split_confirmedResponses.csv)

![Counts of above-addition and below-addition responses repeated in two cell halves for each of 32 programs](../../stats/assay_split/assay_split_figuresProgramRanking.png)

*Each program was measured in the same 104 gene pairs. Rust and blue count the repeatable responses above and below addition, respectively. The program labels identify groups of measured transcripts. Gray completes the bar to the number nominated by the earlier scale check. Equal colored lengths share a rank.* [Vector figure](../../stats/assay_split/assay_split_figuresProgramRanking.svg) · [Full ranked table](../../stats/assay_split/assay_split_programRanking.csv)

| Rank | RNA program | Pairs nominated | Repeated / 104 tested | Above | Below |
|---:|---|---:|---:|---:|---:|
| 1 | Cytosolic ribosomal proteins | 10 | 7 / 104 | 1 | 6 |
| 2 | Respiratory complex I subunits | 6 | 6 / 104 | 6 | 0 |
| 2 | Kinetochore and checkpoint | 8 | 6 / 104 | 4 | 2 |
| 2 | Mitochondrial ribosome | 9 | 6 / 104 | 6 | 0 |

**Two pairs illustrate what the sign means.** For CBFA2T3 + FEV, cytosolic ribosomal protein RNA fell further than either additive rule predicted. It cleared every cutoff in both halves in all ten cell allocations. For CEBPA + CEBPB, kinetochore/checkpoint RNA stayed close to control (mean marker log2 shift +0.010), even though adding the parent shifts predicted a decrease (−0.473). This above-addition response passed in eight of ten allocations. The measurements concern marker RNA abundance. Functional consequences for translation or cell division require separate evidence. [Pair-level measurements and ratios](../../stats/assay_split/assay_split_candidateAdjudications.csv)

## How much evidence supports each call?

- **Same cutoff, separate cells.** Within condition and lane, the analysis divided cells for each single, double and reference pool into disjoint halves. It rebuilt both additive expectations from each half’s own parents and controls. A call required the original sign and sufficient magnitude under log2 and linear-CPM addition, each evaluated on both readouts, in both halves. For each program and readout, the original cutoff was the 90th percentile of absolute departures in the other four pair folds. Of the 192 nominees, 79 passed twice, 109 passed once and four passed neither time. In 179 the direction agreed throughout, so size was the more common source of disagreement. [Prespecified rule](model_plans_halfCellRankingProtocol.md) · [Earlier scale check](model_plans_normanAdditionScales.md)
- **Sensitivity to the choice of cells.** Reassigning the same cells ten ways gave 70–87 repeated responses per allocation. Of the original 192, 42 passed in at least eight allocations, including 39 of the 79 calls in the prespecified split. Using cutoffs estimated within each smaller half reduced the original split count from 79 to 37. The repeated allocations measure sensitivity to sampling within this screen. [All allocations](../../stats/assay_split/assay_split_candidateSeedChecks.csv.gz)
- **Discovery in one half.** The pooled measurements that nominated the 192 include cells from both halves. To check selection effects, we started again from all 3,328 responses and selected candidates using just one half’s own cutoffs. Of 162 discoveries in A, 37 repeated with the same direction in B (22.8%). Of 147 in B, the same 37 repeated in A (25.2%). This gives a more conservative view of how often a newly selected signal repeated using separate cells. [Reciprocal results by direction](../../stats/assay_split/assay_split_reciprocalCheck.csv)
- **Sensitivity to the tested targets.** Removing every pair involving one target at a time moved cytosolic ribosomal protein RNA between ranks 1 and 4. Mitochondrial ribosome ranged from 1 to 11. The small count differences at the top are sensitive to which perturbations were sampled. A program with zero qualifying responses remains inconclusive for biological additivity. [All 70 target omissions](../../stats/assay_split/assay_split_parentOmissionRanks.csv)

## Reproduce the figures

Run all cells in the notebook from a checkout of the repository. The notebook reads the compact Norman development measurements, verifies the rank and network calls, and regenerates six figures on CPU. The results use the frozen native RNA program definitions and the original full-single normalization factors. Joung outcomes remained sealed. [Run All notebook](../../books/assay_split/assay_split_normanProgramRepeatability.ipynb) · [Network figures for the five experiments](model_plans_normanProgramNetworks.md) · [Raw measurement entry point](../../codes/assay_split/assay_split_measureHalfResiduals.py)
