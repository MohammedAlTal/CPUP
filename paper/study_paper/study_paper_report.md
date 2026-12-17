# Predicting cell-program responses to paired genetic perturbations from single-gene measurements

Statistical Machine Learning for Genomics · Fall 2026

Mohammed Al-Tal<sup>1</sup>, Chunni Ji<sup>2</sup>

1. The Fu Foundation School of Engineering and Applied Science, Columbia University
2. Department of Biomedical Informatics, Columbia University

## Abstract

Perturb-seq screens mostly perturb one gene at a time, so the effect of a pair usually has to be predicted. Recent deep-learning models do not beat simply adding the two single effects. We tested how much a learned correction improves on addition for cell programs, groups of marker genes that report a biological process. On 27 reserved pairs in a K562 activation screen, addition gave a mean scaled error of 0.687. Calibrating the sum reduced it to 0.613, and ridge regression to 0.585. A repeatability penalty added to an ensemble did not improve on ridge. Across an expanded set of 32 programs, calibrating the sum explained most of the gain, and adding interaction features changed the error by less than 0.001. In held-out pairs, ridge flagged unusual responses with 33% precision in the K562 screen and 59% in a THP-1 knockdown screen, against about 11% expected by chance. Forecasts for individual programs still missed relationships between programs, and none of 29 relationships found in K562 replicated in THP-1. A calibrated sum of single-gene effects forecasts most of a pair's response, but unusual responses, such as buffering, and the relationships between programs remain difficult to forecast.

## Introduction and datasets

A genetic perturbation deliberately changes the expression of a gene, and the response of the cell can be read out by counting RNA molecules from thousands of genes in individual cells. Perturb-seq combines pooled CRISPR perturbations with single-cell RNA sequencing to measure these responses at scale [1]. Most screens perturb one gene per cell. However, genes act together. Selected pairs have been measured [2], yet the number of possible pairs grows quadratically with the number of genes, so measuring every combination is impractical. This motivates a prediction problem: can the responses to two single perturbations predict the response to their combination? Several deep-learning models, including foundation models, have been proposed for this task. A recent benchmark found that none of them outperformed simple linear baselines, including the sum of the two single effects [3]. We therefore take addition as our starting point and ask how much a learned correction improves on it, and where it still fails.

Forecasting thousands of genes one at a time is noisy and hard to interpret. Single-cell RNA-seq data are sparse and vary from cell to cell, and the expression of an individual gene does not directly report the activity of a biological process. We therefore summarize responses as cell programs. A cell program is a specified list of marker genes that report one process, combined by a rule into a single score. Averaging across genes reduces noise, and gene sets with coherent expression give more robust and interpretable results than single genes [4]. Programs also let us ask about relationships between biological processes. For example, if a perturbation changes both replication and metabolism, how strongly will each move when it is combined with another? Throughout the paper, a parent is one of the single perturbations, a double is their combination, and the ground truth is the program's RNA change measured in cells carrying the double.

In our primary analysis, we used the Perturb-seq dataset of Norman et al. [2], in which genes were activated by CRISPR activation in human K562 cells, a chronic myeloid leukemia cell line. The public filtered count matrix contains 111,668 cell barcodes and 33,694 gene features. We required a confidently assigned perturbation, a cell with a positive RNA count, and at least 30 accepted cells for each double and each of its parents, which left 91,168 cells. All 131 observed gene pairs met this rule, and 105 single-gene conditions were available. We then repeated the analysis in a knockdown screen in the Perturb-seq dataset of Wessels et al. [5], in which Cas13d reduces selected RNA transcripts in human THP-1 leukemia cells. Of 158 observed pair conditions, 136 met the same 30-cell rule, and 26 of the 28 single conditions did (Table 1).

**Table 1.** Datasets and analyses. Eligible singles are single-perturbation conditions with at least 30 cells. Pairs are distinct gene combinations with at least 30 cells in the double and in each of its two parents. Program outcomes are the number of RNA programs forecast in each analysis.

| Analysis | Eligible singles | Pairs | Program outcomes | Use of the doubles |
| --- | --- | --- | --- | --- |
| Initial K562 test (Norman *et al.* [2]) | 105 | 104 development + 27 reserved | 4 | Fit on development pairs and score the fixed forecasts on the 27 reserved pairs |
| Expanded K562 analysis (Norman *et al.* [2]) | 105 | 104 development | 32 | Rotate the held-out pairs across five folds |
| Expanded THP-1 analysis (Wessels *et al.* [5]) | 26 | 136 eligible | 32 | Refit within the knockdown screen and rotate the held-out pairs across five folds |

## Methods & Algorithms

### Program score calculation

As a feasibility study, we first tested the approach on four K562 programs: G1/S (preparation for DNA replication), MHC-I (loading of peptides onto immune-display molecules), glycolysis (enzymes of glucose and lactate metabolism), and erythroid output (red blood cell development). They contain four, four, nine and four marker genes, respectively, which we fixed before using double outcomes to judge any forecast (Table 2).

To account for differences in sequencing depth, we pooled counts across the cells in each condition and expressed each gene in counts per million (CPM). We compared this abundance with non-targeting control cells from the same sequencing lanes. For each marker gene $g$, the change was the base-two logarithm of the ratio to its control, with 0.05 CPM added to both values so that zero counts could be used:

$$
d_g = \log_2(X_g + 0.05) - \log_2(B_g + 0.05),
$$

where $X_g$ is the abundance in the perturbed condition and $B_g$ the abundance in matched controls. A shift of +1 is a twofold increase. A program's response is the average of its marker shifts. In Norman, singles, development doubles and test doubles each used their own set of 2,425 control cells, so that an unusual value in a shared control could not make input and outcome agree by construction.

For the broader comparison, we curated 39 manual programs shared by both the K562 and THP-1 screens and scored them under the same rule. Marker lists were reviewed against Reactome pathway entries [6], MitoCarta3.0 for respiratory complexes [7], and primary literature. We matched gene identifiers across screens and excluded genes targeted in either screen. A marker needed detectable RNA in at least 5% of non-targeting control cells and at least one pooled count per million in each screen. Programs with fewer than four markers were excluded, and broad or ambiguous programs were reserved for sensitivity analyses. This left 32 primary programs covering 749 genes ([Appendix S2](../suppl_notes/suppl_notes_appendix.md#s2-how-the-endpoints-and-models-were-chosen)).

### Forecasting an unseen double perturbation

To measure how much the singles already explain, our first model simply added their responses. For parent shifts a and b, the expected double is a + b. The departure from addition is the measured double shift minus a + b.

To learn a correction without fitting a large model to roughly one hundred pairs, we used ridge regression [8]. For each program, we predicted the departure from addition, r = y − (a + b), where y is the measured double shift and a and b are the parent shifts. Shifts were first divided by each program's typical single-gene response, so that the penalty has the same strength in every program. The prediction used three features that are unchanged when the two genes are swapped: the sum s = a + b, the absolute gap u = |a − b|, and the product p = ab, standardized using the training pairs. We chose the coefficients to minimize

$$
(1/n)\sum_i (r_i-\beta_0-\beta_1s_i-\beta_2u_i-\beta_3p_i)^2 + \lambda(\beta_1^2+\beta_2^2+\beta_3^2),\quad\text{with }\lambda=0.1
$$

The penalty discourages large coefficients based on a few pairs. Our simpler comparator, calibrated sum, used the sum alone. In the initial four-program test it multiplied the sum by a fitted slope between zero and two, with no offset. In the expanded analysis it learned both a slope and an offset by the same ridge fit as above.

Addition makes no assumptions about the pair, while ridge learns a correction from other pairs. An ensemble blends such forecasts and can generalize better than either alone. We learned how much of the ridge correction to add back to the raw sum: a weight of zero gives addition and a weight of one gives ridge. Each program had its own weight, pulled toward a shared weight when its own data offered little guidance. To favor stable forecasts, we added a repeatability penalty. For each pair, we forecast from two independent halves of the parent and control cells, repeated across ten splits, and penalized weights whose forecasts disagreed. The ordinary ensemble used no penalty, and the penalized ensemble used a penalty coefficient of 0.25.

To test for nonlinear departures from addition (synergy or buffering), we compared five forecasts on the 104 development pairs and 32 shared programs, using the same five-fold rotation: raw addition, and ridge models using the sum alone, the sum with the absolute gap, the sum with the product, and all three features. We also fitted a shallow regression tree to the remaining error of the calibrated sum, with the sum and absolute gap as splitting variables. Each leaf required at least 12 training pairs, and the tree depth (one or two splits) was selected in an inner rotation within each training set. Interactions would be supported if these models lowered the error relative to the sum alone.

### Evaluation

To measure generalization to a new combination, we kept all cells and guide arrangements of a pair together. We divided the 104 pairs into five groups, trained on four and forecast the fifth, rotating until every pair had a prediction (Table 1). The ensemble learned its weights from predictions made in an inner, nested rotation inside the training data. In the initial four-program K562 test, we fitted on all 104 pairs and fixed the forecasts before scoring the 27 reserved pairs. Both singles were known for every test pair, and in 24 of the 27 each parent had also appeared with another partner during development, so this test concerns new combinations of measured singles. The expanded K562 and THP-1 development analyses used the five-fold rotation (Table 1). For the retrospective K562 network in Fig. 3, we used the expanded forecasts saved before measuring those programs on the 27 previously tested pairs.

We used two evaluations, one for typical accuracy and one for finding unusual responses. First, we averaged the absolute error between forecast and measurement. Each program's error was divided by the root mean square of its single-target shifts, with a floor of 0.05 log₂ units, and programs were weighted equally within a pair. Second, we asked whether a method could flag unusual doubles in advance. For each program, a double counted as an unusual response if its departure from addition, in either direction, exceeded the 90th percentile of departures in the training folds. Each method ranked the held-out candidates and flagged the highest-scoring tenth in each fold. We compared the calibrated sum and ridge with a partner-weighted classifier, which learned from earlier doubles sharing a parent and gave more weight to those whose other parent had a similar RNA profile.

To compare our models with published forecasts, we used the five Norman splits released by Ahlmann-Eltze et al. [3]. In each split, we fitted the calibrated sum and ridge on 62 training doubles. We then scored them and the comparison methods on the same 62 other doubles (31 validation and 31 test), as in the authors’ evaluation. We averaged each program’s marker values in the released expression profiles and subtracted its control mean. We scaled errors using the 100 training singles. For the uncertainty in differences between models, we resampled gene pairs, keeping each pair’s appearances across splits together. This gives a program score on the authors’ expression scale. Our original screens used log₂ shifts in pooled RNA counts. For the separate SHERLOCK comparison [9], we followed the authors’ 22-pair split and their pooled gene-level correlation.

## Implementation

Our analysis is implemented in Python (NumPy, pandas, scikit-learn) and is available in the project [repository](https://github.com/MohammedAlTal/CPUP). Marker lists, gene identifiers, pair assignments and control membership are stored separately from the code, and the repository README gives the commands to reproduce the reported results. The [supplementary appendix](../suppl_notes/suppl_notes_appendix.md) provides the program definitions, robustness checks and supporting results.

**Table 2.** Marker genes for the four programs in the initial K562 analysis.

| Program | Markers |
| --- | --- |
| G1/S replication | PCNA, MCM2, MCM7, E2F1 |
| MHC-I loading | B2M, HLA-C, TAP2, TAPBP |
| Glycolysis | GAPDH, ENO1, ALDOA, LDHA, PKM, PGK1, TPI1, HK1, GPI |
| Erythroid output | ALAS2, GYPA, SLC25A37, ANK1 |

## Results

### Learning improves on raw addition, with little extra gain from the penalty

On the 27 reserved Norman pairs, addition gave a scaled mean absolute error of 0.6871. The calibrated sum reduced it to 0.6127, and ridge to 0.5853, a 14.8% reduction relative to addition (Fig. 1A). Ridge lowered the error in all four programs, most for MHC-I (0.828 to 0.597) and glycolysis (0.531 to 0.415), and least for G1/S (0.849 to 0.836).

To isolate the contribution of the repeatability penalty, we compared two ensembles with identical inputs and fitting procedures. The penalty lowered the error from 0.5943 to 0.5904. It improved 16 pairs and worsened 11. The mean paired difference was 0.0039, with a 95% bootstrap interval of −0.0024 to +0.0100 that includes zero (Fig. 1B). Neither ensemble outperformed ridge alone (0.5853).

![A bar chart of forecast error for eight models beside intervals for the change in error with the repeatability penalty.](study_paper_figureOne.png)

**Figure 1. Forecast errors for the initial four programs on 27 reserved Norman pairs.** All models forecast the same 108 measured program shifts (27 pairs × 4 programs). Lower error is better. (A) Scaled mean absolute error for each model. (B) Per-pair change in error from adding the repeatability penalty to the ensemble, with every other part of the ensemble held fixed. Values above zero favor the penalty.

### Most of the benefit on 32 programs comes from calibrating the sum

The gain from ridge raised the question of whether it had learned nonlinear interactions between the two singles or had mainly rescaled their sum. We tested this on the 104 Norman development pairs and 32 fixed programs. Raw addition gave a scaled mean absolute error of 0.6222, and calibrating the sum reduced it to 0.5403. Adding the parent gap gave 0.5402, adding the product gave 0.5437, and adding both gave 0.5400, so the interaction features changed the error by less than 0.001 beyond calibration. A shallow regression tree, which let the correction vary between groups of similar parent responses, increased the error to 0.5524 and worsened 61 of the 104 pairs. The calibrated sum improved 31 of the 32 programs, and in 159 of 160 program-by-fold fits the fitted slope on the raw sum was below one. Adding the singles at full strength therefore tended to overstate the size of the double response.

We repeated the comparison in the Wessels knockdown screen by fitting the same predictors to its training folds. The calibrated sum again accounted for most of the gain over raw addition, and ridge and the ensemble gave similar errors in both screens (Table 3).

We also examined where the calibrated sum might fail ([Appendix S3](../suppl_notes/suppl_notes_appendix.md#s3-what-joshs-four-nonlinearity-checks-found)). Among pairs whose singles moved in opposite directions, only those whose double was above the sum had a higher error than raw addition (0.499 to 0.603). However, this did not hold when separate halves of the cells defined the group and measured the error (0.962 to 0.885, and 0.776 to 0.729 with the halves swapped). We also compared two ways of adding the singles. Adding log shifts gave a lower error than adding counts per million (0.6222 vs 0.6783). We identified 357 unusual responses among the 3,328 pair–program responses in the Norman dataset (10.7%), meaning doubles that departed from addition by more than the 90th-percentile cutoff for their program. Of these, 192 remained unusual in the same direction when the singles were added on the count scale instead, and 79 of those were unusual again when each half of the cells was analyzed separately. Only these 79 responses are therefore robust to the choice of scale and the sample of cells.

**Table 3. Predicting the same 32 programs from the two singles alone.** Entries are mean scaled absolute errors for held-out pairs within each screen. Lower values indicate closer predictions.

| Training and evaluation screen | Raw addition | Calibrated Sum | Ridge | Ordinary Ensemble | Ensemble with repeatability penalty |
| --- | --- | --- | --- | --- | --- |
| Norman *et al.*, 104 pairs [2] | 0.6222 | 0.5403 | 0.5400 | 0.5412 | 0.5401 |
| Wessels *et al.*, 136 pairs [5] | 0.9701 | 0.4032 | 0.3985 | 0.3985 | 0.3985 |

### Ridge flags unusual responses above chance in both screens

To test whether unusual responses can be identified before the double is measured, we asked each method to flag the highest-scoring tenth of held-out candidates, using cutoffs from the training folds only. In the Norman dataset, ridge flagged 336 candidates and 110 were unusual responses, giving a precision of 32.7% against a chance rate of 10.7%. Its recall was 30.8%, so most unusual responses remained unflagged.

In the Wessels dataset, 471 of 4,352 responses (10.8%) were unusual. Ridge flagged 438 candidates and 260 were unusual, giving a precision of 59.4%. The partner-weighted classifier found 267 and the calibrated sum 264, so the best method exceeded the calibrated sum by only three. However, Wessels had many more unusual responses above addition than below it (405 vs 66), whereas Norman was nearly balanced (187 vs 170). The precision of the two screens is therefore not directly comparable, because most unusual responses in Wessels were above addition, the direction that was easier to predict.

![Precision–recall curves for three predictors in the Norman and Wessels screens.](study_paper_figureTwo.png)

**Figure 2. Precision and recall for unusual responses.** Dashed lines show the fraction of unusual responses in each screen. Diamonds mark flagging the top tenth of candidates in each fold.

### Relationships between programs did not replicate across screens

We also asked whether programs move together across pairs, by comparing how pairs rank on each program's response. In the initial four-program test, the strongest measured association was between glycolytic and erythroid RNA (Spearman correlation −0.671). The penalized forecasts gave only −0.087, although they recovered the MHC-I–erythroid relationship (−0.377 predicted, −0.390 measured). In a retrospective extension on the same 27 pairs, the model recovered the strong positive association between respiratory complexes I and V (0.943 measured, 0.882 predicted) and overestimated the association between ribosome biogenesis and translation (0.683 measured, 0.853 predicted, Fig. 3).

Separately, we tested whether 29 relationships between departures from addition found in Norman also held in Wessels. A relationship counted as replicated if it kept its sign and had an absolute correlation of at least 0.35 under both addition scales and both cell-half orientations, and in at least eight of ten cell divisions. None of the 29 relationships replicated. Accurate forecasts for individual programs therefore do not guarantee that the relationships between programs are recovered or that they carry over between screens.

![Measured and forecast correlations across 27 gene pairs. Both networks show 10 programs and the same 15 associations.](study_paper_expandedNetwork.png)

**Figure 3. Measured and predicted relationships between ten programs on the same 27 Norman pairs.** Each line gives the Spearman correlation between two program responses across gene pairs. Solid blue lines show responses that move together, dashed red lines show responses that move in opposite directions, and thicker lines show stronger associations. Both panels include the six links from the original four-program analysis. We added three pairs of programs involved in respiration, protein synthesis and protein quality control. We connected each added program to one original program using the 104 development pairs. [Edge selection and complete correlation table](README.md#expanded-figure-3) · [Appendix S7](../suppl_notes/suppl_notes_appendix.md#s7-which-kinds-of-links-did-the-network-analyses-test)

### Simple models gave the lowest errors on an external program comparison

We asked whether the result held when other methods predicted the same pairs. On the five splits from Ahlmann-Eltze et al. [3], mean scaled error across our 32 programs was 0.404 for addition, 0.359 for the calibrated sum and 0.353 for ridge (Fig. 4). Ridge beat addition in all five splits, lowering mean error by 12.7%. Its gain over the calibrated sum was small (0.006, 95% paired bootstrap interval −0.004 to 0.016). Geneformer had the lowest error among the seven published learned models (0.525). The 310 evaluations covered 122 distinct pairs, because some pairs appeared in more than one split. [Program scores](../../stats/bench_score/bench_score_programRanking.csv) · [Paired comparisons](../../stats/bench_score/bench_score_programContrasts.csv)

The public archive contained all 749 marker names after matching gene aliases. The archive recorded zeros for 37 marker genes in every observed profile, including all 15 markers for respiratory complex V. Across the 31 programs whose scores varied, error was 0.364 for ridge and 0.417 for addition. Restricting the analysis further to the 26 programs in which every marker varied gave the same result (0.375 versus 0.430). These rankings use our program readout of the released predictions. On the authors’ original 1,000-gene readout, our gene-wise ridge gave a mean Euclidean error of 2.392 versus 2.766 for addition. [Marker coverage](../../stats/bench_score/bench_score_programCoverage.csv) · [Gene-profile scores](../../stats/bench_score/bench_score_ranking.csv)

SHERLOCK reported a different quantity [9]. On 22 held-out pairs and 3,270 genes, its five runs had a mean Pearson correlation of 0.836 between predicted and measured RNA effects (range 0.829–0.841). On the same genes and pairs, addition gave 0.872 and our gene-wise ridge gave 0.888. The public release provides aggregate scores. Its output genes cover 532 of our 749 markers and contain every marker for only four of the 32 programs. A head-to-head score for all 32 programs would require SHERLOCK predictions for the 217 missing markers as well as its predictions for each test pair. [SHERLOCK scores](../../stats/bench_sherl/bench_sherl_scores.csv) · [Marker coverage](../../stats/bench_sherl/bench_sherl_programCoverage.csv)

![Vertical bars compare scaled error for four methods on 32 programs and gene-level correlation for our ridge, addition and SHERLOCK. Each bar shows its score.](study_paper_programBenchmarks.png)

**Figure 4. Forecast accuracy on two Norman benchmarks.** Left, mean scaled error for 32 programs on the five Ahlmann-Eltze splits. Lower is better. We show our two models, addition and the best of the seven published learned models. [All eleven scores](../../stats/bench_score/bench_score_programRanking.csv). Right, correlation across 3,270 genes and 22 pairs on the SHERLOCK split. Higher is better. The SHERLOCK bar is the mean of five reported runs. Each panel has its own scale. [Appendix S9](../suppl_notes/suppl_notes_appendix.md#s9-what-was-compared-with-published-methods)

## Discussion

A calibrated sum of the two single responses gave a useful first forecast. In the initial four-program test, ridge improved on it. Across 32 programs, its interaction features changed the error by less than 0.001, and the repeatability penalty did not improve the ensemble beyond ridge. This agrees with a recent benchmark in which simple linear predictors matched deep-learning models [3]. In our data, the gain came mainly from the fact that doubles responded less strongly than the sum of their singles.

Unusual responses are the biologically interesting cases. Ridge flagged them above chance in both screens (precision 33% in K562 and 59% in THP-1, against about 11%), but most remained unflagged (recall 31% in K562). We examined one unusual response in the Wessels dataset, the joint knockdown of MED22 and MED24, two subunits of the Mediator complex. Adding the single effects predicted that ribosome-biogenesis RNA would fall by 1.283 log₂ units, but it fell by 0.586, a smaller decrease that held in 39 of 48 markers and in both guide orders ([Appendix S10](../suppl_notes/suppl_notes_appendix.md#s10-biological-follow-up-and-boundaries-of-external-evidence)). This buffering is consistent with overlapping functions of two subunits of one complex. The RNA measurements were taken at one time point and could also reflect different proportions of cell states or shifts in total RNA. Relationships between programs were also hard to recover. In the initial test, the forecasts missed the strong glycolysis–erythroid relationship, and none of 29 relationships found in K562 replicated in THP-1.

Our findings are limited by 27 reserved pairs from one cell line, parents shared between pairs, and two screens that differ in assay and cell line. A prospective experiment could fix the marker panel and expected direction in advance, repeat selected singles and doubles in independent cultures, and measure both marker RNA and a functional outcome. Until then, our model offers a way to choose informative gene combinations for follow-up and a quantitative expectation against which their measured effects can be judged.

## Contributions

Mohammed Al-Tal and Chunni Ji contributed equally to the project. They shaped the research design together and interpreted the results. Mohammed proposed the program-centered question, developed the computational prediction and validation workflow with Codex assistance, and used Codex to test the software. Chunni identified datasets, developed the program panels, documented their biological context and initial validation, and reviewed model comparisons and the interpretation of replication. The course teaching team provided feedback on ensemble generalization and nonlinearity.

## References

1. Dixit A, Parnas O, Li B, Chen J, Fulco CP, Jerby-Arnon L, et al. Perturb-seq: Dissecting molecular circuits with scalable single-cell RNA profiling of pooled genetic screens. Cell. 2016 Dec 15;167(7):1853-1866.e17.
2. Norman TM, Horlbeck MA, Replogle JM, Ge AY, Xu A, Jost M, et al. Exploring genetic interaction manifolds constructed from rich single-cell phenotypes. Science. 2019 Aug 23;365(6455):786–93.
3. Ahlmann-Eltze C, Huber W, Anders S. Deep-learning-based gene perturbation effect prediction does not yet outperform simple linear baselines. Nat Methods. 2025 Aug 4;22(8):1657–61.
4. Liberzon A, Birger C, Thorvaldsdóttir H, Ghandi M, Mesirov JP, Tamayo P. The Molecular Signatures Database (MSigDB) hallmark gene set collection. Cell Syst. 2015 Dec 23;1(6):417–25.
5. Wessels HH, Méndez-Mancilla A, Hao Y, Papalexi E, Mauck WM 3rd, Lu L, et al. Efficient combinatorial targeting of RNA transcripts in single cells with Cas13 RNA Perturb-seq. Nat Methods. 2023 Jan;20(1):86–94.
6. Milacic M, Beavers D, Conley P, Gong C, Gillespie M, Griss J, et al. The reactome pathway knowledgebase 2024. Nucleic Acids Res. 2024 Jan 5;52(D1):D672–8.
7. Rath S, Sharma R, Gupta R, Ast T, Chan C, Durham TJ, et al. MitoCarta3.0: an updated mitochondrial proteome now with sub-organelle localization and pathway annotations. Nucleic Acids Res. 2021 Jan 8;49(D1):D1541–7.
8. Hoerl AE, Kennard RW. Ridge regression: Biased estimation for nonorthogonal problems. Technometrics. 1970 Feb;12(1):55–67.

9. Zhang M, Myers JD, Shi L, Giglio RM, Chatterjee S, McFaline-Figueroa JL, et al. SHERLOCK: Structured representation learning and causal inference of downstream perturbation effects. bioRxiv. 2026. [Preprint](https://doi.org/10.64898/2026.09.25.754573) · [Norman analysis](https://github.com/azizilab/SHERLOCK_Reproducibility/blob/c8c7a3b05c6757a3398c29ceac8918d37afbec02/scripts/norman/1_norman_analysis.ipynb)
