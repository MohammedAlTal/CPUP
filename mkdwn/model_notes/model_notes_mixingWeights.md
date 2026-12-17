# Estimating program-specific mixing weights

The [v1 release](../score_notes/score_notes_v1Test.md) includes the seven planned predictors and their eighth, repeatability-penalized comparator.

The two predictions used here are the additive prediction $A$ and the ridge-corrected prediction $R$. Their difference is the proposed correction.

Split the development pairs into five fixed folds as specified in [Evaluation](../score_notes/score_notes_pairSplit.md). Fit the correction model on four folds and predict the fifth. Repeat so each development pair has one out-of-fold correction $q_{ik}$ and observed residual $r_{ik}$. Index development pairs by $i$ and the four signed-off primary endpoints by $k$. Use only those endpoints to estimate the shared weight and pooling strength. Define $C(u)=\min(1,\max(0,u))$.

- **Shared weight.** Pool all development pairs and approved primary endpoints and compute $w_0=C(\sum_{ik}q_{ik}r_{ik}/\sum_{ik}q_{ik}^2)$. Use zero if the denominator vanishes.
- **Program weights.** Set $\tau=10\,\mathrm{mean}_{ik}(q_{ik}^2)$. For each program use $w_k=C((\sum_iq_{ik}r_{ik}+\tau w_0)/(\sum_iq_{ik}^2+\tau))$. The fixed multiplier gives the shared weight the influence of ten corrections of typical squared size. When all corrections for a program are zero, use the shared weight and flag that the experts agree on every development prediction.

Refit each ridge expert on all development pairs, freeze the weights, and predict $A+w_k(R-A)$ on the locked test pairs. Multiply predictions by $s_k$ to report shifts in native units. At prediction time, the only pair-specific inputs are the two measured singles.

## Comparisons that explain a gain

Evaluate zero shift, addition alone, ridge alone, a 50:50 average, a blend with the single shared weight, and the proposed program-specific blend on identical test pairs. Add a **calibrated addition** comparator to test how much a simple rescaling of the parents can explain. Per program fit the no-intercept slope $c_k=\min(2,\max(0,\sum_i A_i y_i/\sum_i A_i^2))$ on development pairs only, using $c_k=1$ for a zero denominator. Predict $c_kA$. The comparison with the shared-weight blend tests the specific value of program-dependent mixing. Report all constituents even when a simpler predictor has the lowest error.

[Draft map](../README.md) · [Adding single responses and learning a correction](model_notes_predictors.md) · [Holding out complete gene pairs](../score_notes/score_notes_pairSplit.md) · [Candidate penalty for unstable pair predictions](model_notes_repeatabilityPenalty.md)
