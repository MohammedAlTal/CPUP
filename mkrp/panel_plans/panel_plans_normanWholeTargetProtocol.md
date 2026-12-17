# Can co-response ridge predict pairs containing a target withheld from training?

## What is held out?

Use the original 104 Norman development pairs and their 32 fixed RNA outcomes. For each of the 70 distinct targets in these pairs, train on **all** development pairs that omit that target. Score only pairs that contain it. Exclude that target’s single-activation profile from panel discovery, outcome scaling, PCA fitting, feature standardization and ridge training. At prediction time, measure the known RNA response of each parent single, including the held target, and transform it using that fold’s fixed panels and parameters. The task is forecasting a double when its target’s single response can be measured. Historical Norman pairs and Joung outcomes are outside this experiment.

## How are panels rebuilt?

The supplied Norman register records final gene memberships and describes clustering genes that respond together across single perturbations. It does not provide the full clustering recipe. Freeze the following reconstruction before inspecting whole-target errors. The earlier screen retained seven auxiliary panels, with a median of ten genes per panel. Use those counts to set model capacity and relearn memberships from scratch. [Panel provenance and training rules](panel_plans_familyModelProtocol.md) · [Previous matched control](panel_plans_matchedRandomFeatureProtocol.md)

1. Retain the existing 7,089 control-qualified genes after excluding the perturbation targets and all 749 marker genes of the 32 RNA outcomes. Use the archived lane-matched, full-single log2 RNA shifts.
2. Among the **104 allowed singles**, select the 500 genes with largest across-single variance. Center each gene profile and scale it to unit Euclidean length. Cluster genes with Lloyd k-means, seven centers, ten initializations and seed 4480. Within each cluster retain the ten genes nearest its center, or all if fewer than ten. Break gene-level ties by stable gene ID. Drop clusters with fewer than four markers and require at least three independent components.
3. Score the mean marker shift per panel. Use the exact same 499 archived gene assignments, in the same order across target holdouts, to reassign each fold’s learned memberships. These controls preserve its sizes and overlap and closely match basal expression and detection. They do not explicitly match single-perturbation responsiveness. Any advantage can arise from selecting responsive genes, grouping them, or both.

## Training and comparisons

Fit three auxiliary principal components on the singles of the training pairs’ parents. The previous residual ridge uses the parent sum, absolute difference and product for the anchor program and for each auxiliary component. Retain its intercept and ridge penalty of 0.1. Scale each outcome by its RMS across the permitted singles, floored at 0.05. Estimate ridge feature means and standard deviations from training doubles only. Also report raw addition and ridge using only the anchor program’s three features.

Each pair receives two honest predictions, one for each possible held parent. Take absolute error for each prediction **before** averaging those two errors. Give each pair and each of the 32 outcomes equal weight. The primary comparison is the observed mean scaled absolute error versus the 499 matched random errors. Report the signed and percent reduction relative to the matched mean, its central 95% draw range, and the one-sided Monte Carlo probability (1 + number of random assignments as good as or better than biological) / 500. A positive advantage with P ≤ 0.05 supports this single prespecified comparison. This is a follow-up to the selected co-response ridge result.

Give equal weight to each of the 70 held targets as a sensitivity check. Also remove every prediction for all pairs incident to one target at a time from scoring and report the range of primary gains. These overlapping checks describe concentration of the gain among evaluated targets. Report per-target case counts and per-program gains descriptively.

As a secondary reference, learn the same reconstructed panels using all 105 single activations, then score the original five pair-held-out folds with the same 499 controls. Refit the projection on each training fold’s parents and ridge on its training doubles. This reference separates the new panel recipe from the archived seven fixed panels. The two split designs also differ in training-pair composition and scaling. Compare each model with its own matched controls.
