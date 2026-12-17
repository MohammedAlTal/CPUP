# Adding single responses and learning a correction

When both single-gene activations have been measured, does learning how much correction each program needs improve predictions for an unseen pair? The hypotheses are that some programs follow addition closely and that others have reproducible departures. A fitted weight describes predictive performance on this screen. It carries no mechanistic interpretation by itself.

## Two predictors

Use the lane-matched shifts for the four signed-off primary endpoints in each of the seven planned predictors. [Program panel and scores](../panel_notes/panel_notes_responseScoring.md) Keep the lane- and construct-balanced S/D/T controls assigned to singles, development doubles, and test doubles, respectively. All models use the same single-gene features. For program $k$, set $s_k$ to the root mean square of the shifts across eligible **single-gene conditions**, with a floor of 0.05 in native log₂ units. Divide all shifts for that program by $s_k$, preserving zero as the control reference. Write $x_a,x_b$ for the two scaled single responses and $y$ for the scaled observed double response. Each unordered pair contributes one training row.

1. **Addition.** Predict $A=x_a+x_b$. This uses only the two measured parent responses. Addition performed strongly in an independent Norman benchmark. [Ahlmann-Eltze et al.](https://www.nature.com/articles/s41592-025-02772-6)
2. **Regularized correction.** Fit one ridge model per program to the residual $r=y-A$. Its three features are $x_a+x_b$, $|x_a-x_b|$, and $x_ax_b$. They describe combined response, disagreement, and whether the parents move in the same direction. Swapping the two parents preserves all three. In each fit, subtract each feature's training mean and divide by its training population standard deviation, using divisor one for a constant column. Call the resulting row $z_i$. Minimize $n^{-1}\sum_i(r_i-b-z_i^\top\beta)^2+0.1\lVert\beta\rVert_2^2$, leaving the intercept $b$ unpenalized. The expert's prediction is $R=A+b+z^\top\beta$.

The development release uses all 105 measured single conditions passing the 30-cell threshold to set the four scales. This includes eligible singles without a partner in the frozen cohort. The release records each parent contribution to every forecast. [Scales and development results](../score_notes/score_notes_developmentAddition.md)

Adding a correction $wq$ changes squared error relative to addition by $w^2q^2-2wqr$, where $q=R-A$. A large correction incurs a quadratic cost. It earns that cost back when its direction and magnitude predict the observed residual across new pairs.

[Draft map](../README.md) · [Estimating program-specific mixing weights](model_notes_mixingWeights.md) · [Lane-matched program response scores](../panel_notes/panel_notes_responseScoring.md)
