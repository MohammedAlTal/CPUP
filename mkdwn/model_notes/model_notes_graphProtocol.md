# Does a program's strongest association help predict its response?

## Comparison specified before the graph fits

Use the 104 Norman development pairs, their original five folds and four fixed RNA endpoints. The 27 v1 test outcomes stay outside this comparison. The task is to predict a new **combination** using its measured parent singles. The previous three- and twelve-feature results are already known. This analysis is exploratory.

Each output starts with the sum of its two single log₂ RNA shifts. Fit a ridge correction to the observed double minus that sum. Divide each program by its own frozen single-response RMS. One program contributes the sum, absolute difference and product of its scaled parent shifts. Standardize the predictors inside each fit. Keep the unpenalized intercept and the original mean-square loss plus squared-slope penalty.

| Method | Inputs available for an output |
|---|---|
| Own | Three features from that program |
| All | Twelve features from all four programs |
| Graph | Own plus the three features of the one other program with highest absolute Spearman correlation to this output among training doubles |
| Random | Own plus one other program chosen uniformly, independently for each output, fixed across folds for a given map |
| Addition | Parent sum alone for context |

There are three alternatives for each of four outputs. Evaluate all 81 fixed maps. A map assigns predictors to outputs and need not be symmetric. The underlying measured correlations are symmetric. For random prediction error, average the three candidate **losses** for each output. For a relationship, average the nine correlation estimates and separately average their nine absolute gaps from RNA. These give the exact averages over the 81 maps. The maps share fitted models and data. They are a descriptive reference distribution.

## Learn the graph within training

In each outer training set, rotate over the remaining fold IDs for inner validation. Relearn the graph on every inner training subset, excluding its validation pairs. Use absolute correlations for selection, retaining signs for interpretation. Break ties in the frozen program order. Select one penalty per output and method by pooled inner absolute error over 10, 1, 0.1 and 0.01, in that order on ties. Rebuild the graph and fit on the outer training pairs, then predict its held-out pairs from parent data only. Each fixed neighbor model has its own matched tuning. Verify the own and all forecasts against the previous comparison. No scGPT embedding or masked single-cell score enters these fits.

## Does finite-cell noise change the neighbor choice?

As an additional method comparison, use the [300 cell resamples](model_notes_varianceProtocol.md) of the training doubles. Estimate how often each candidate wins the strongest absolute correlation in the resampled measurements. Combine the three six-feature corrections in those proportions. Use a common penalty for the three candidates, chosen by validation error of the combined prediction. Repeat with equal weights to isolate what the resampling weights add beyond averaging. Recompute all weights on each inner and outer training subset. These resamples preserve paired program measurements and shared reference draws. The weights quantify sensitivity to which cells were sampled, conditional on the available perturbations.

## Evaluation

Primary contrast is graph minus random standardized mean absolute error. Compare graph with own and all, all with own, and resampling weights with equal weights. Report pair wins and percentile ranges from 10,000 paired draws of 104 pairs (seed 4548) holding the predictions fixed. Repeat the fits excluding every double incident to each of 70 parents in turn, keeping the single measurements available. Average the two parent-exclusion losses per pair before summarizing. Shared parents and overlapping folds limit inference.

For each method, show all six Spearman correlations of held-out program responses across 104 pairs and the mean absolute difference from the observed correlations. Recompute correlations in paired resamples for the main method differences. Correlation recovery and prediction error answer different questions. Links describe co-response or predictor choice. They do not identify a regulatory direction.

[Original feature comparison](../score_notes/score_notes_parentHalfTraining.md) · [Edge definitions](../embed_notes/embed_notes_edgeAndFeatureValidation.md)
