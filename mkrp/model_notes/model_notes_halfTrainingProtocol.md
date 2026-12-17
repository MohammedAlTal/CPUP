# Parent-half training protocol

Specified before fitting the two training arms. The question is whether separating the parent measurements used in the features and residual labels reduces error on **observed doubles**. The earlier [residual check](../score_notes/score_notes_parentHalfResiduals.md) changed the reference during evaluation.

## Matched comparison

Use the four signed endpoints, their 105-single RMS scales and the 104 development pairs in the original five folds. Use the ten archived splits of single cells and S controls (4500–4509). The measured double shift Y uses D controls. Preserve all rows of a pair in one outer fold and one inner fold. Only the training pairs supply the feature means, standard deviations, intercept and slopes.

For each program and split, use standardized single shifts a and b from half A to form (a + b, |a − b|, ab). Fit one ridge to Y − S_A and the other to Y − S_B, where S is the sum of the two single shifts from the indicated half and all terms share the program scale. Swap A and B. Pool 20 rows per training pair with equal weights, minimizing mean squared error plus λ times squared slope norm. Each pair contributes the same total weight. The 20 rows are repeated measurements of one pair.

For the primary contrast fix λ = 0.1 as in v1. Use both full single responses to compute the held-out features and the common additive offset. Score one prediction per arm, pair and program against Y. Include addition and the original full-parent ridge as references. Average absolute errors divided by the fixed program scales equally over the four programs and 104 pairs. Positive same-minus-opposite error favors opposite-half training. Report per-program native log₂ errors, fold averages and paired wins. For descriptive uncertainty resample the 104 paired predictions with replacement 10,000 times (seed 4482), keeping all programs together. These ranges condition on the fits and do not account for shared parents.

## Secondary comparisons

Repeat with λ in {0.01, 0.1, 1, 10}. Within each outer training set, rotate through its original remaining fold IDs, predicting inner validation doubles from full singles. Minimize pooled held-out absolute error per program, using the average of both arms' errors to choose a shared λ and the larger value for exact ties. This keeps the regularization matched. Report separately.

For the distinct feature question, train on full-parent residuals. Compare the same program's three features to all four programs' twelve features with the same grid, tuned separately per width and output in the inner folds. Report the six observed and predicted Spearman associations. As a parent generalization check, withhold all doubles containing each parent in turn, retaining the available single measurements. Repeat tuning inside each reduced training set. Average the two endpoint-specific losses within each pair before summarizing. Identify cases where the partner also disappears from training.

All of these comparisons describe development data. The 27 previously assessed pairs supply no outcomes here. The expanded panel registry supplies no labels, exclusions or tuning decisions for these comparisons.
