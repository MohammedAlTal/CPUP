# Where does the Norman co-response ridge gain come from?

This is a follow-up to the [five-family matched control](panel_plans_matchedRandomFeatureResults.md). Use only its Norman co-response ridge arm. Retain the original 104 development pairs, five folds, 32 program outcomes, seven auxiliary co-response panels and 499 matched gene assignments. Each assignment supplies the same features and partitions as before. Check the biological predictions and every draw’s pair-averaged errors against the original archives before interpreting the breakdown.

## Which programs contribute?

Use the existing per-program scaled absolute error. For each endpoint compute the average error of its 499 random assignments minus its biological error, over the same held-out pairs. Rank by this signed error reduction. Each endpoint contributes one thirty-second of its reduction to the overall reduction. Report each contribution as a fraction of the net improvement, allowing losses to offset gains. Report percentage improvements relative to each endpoint’s own random mean separately.

Give paired 95% percentile intervals from 4,000 resamples of whole pairs within the five folds, seed 4480, holding fitted forecasts and the 499 draws fixed. These are pointwise intervals. For a simultaneous screen, standardize each endpoint’s mean error against the mean and standard deviation of all 500 assignments, including the biological one. Lower error gives a higher standardized score. Set constant-endpoint scores to zero. For each random assignment take the highest score across the 32 programs. Compare each observed score with these 499 maxima, using (1 + number at least as high) / 500. This tests how unusual the score is under the joint matched-gene null, retaining correlations among the endpoints. Also report individual randomization probabilities and their Holm adjustment. With 499 draws the minimum possible Holm value across 32 endpoints is 0.064. This breakdown follows selection of a promising family and model.

## Does one target account for the gain?

For each target appearing on either side of a development pair, drop every pair that includes it from scoring. Retain the original out-of-fold forecasts for the remaining pairs. Apply that identical mask to the biological assignment and every matched control. Report the number of pairs removed, remaining error and gain, and rank against the 499 controls for each omission. Repeat within each endpoint to locate programs whose gain changes sign. The omissions overlap and constitute a sensitivity analysis. Prediction for an unseen target would require a different training split.

Use Norman development outputs exclusively. Keep Joung and the historical Norman 27 outside this analysis.
