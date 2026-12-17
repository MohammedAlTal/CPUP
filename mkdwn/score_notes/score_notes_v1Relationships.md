# Which relationships between programs did the forecasts preserve?

Across double activations, the strongest measured relationship on the 27 test pairs was between glycolytic enzymes and erythroid output (Spearman ρ = **−0.671**). The penalized ensemble predicted a much weaker relationship (**−0.087**). MHC-I and erythroid output were closer, with **−0.390** measured and **−0.377** predicted. Accurate prediction of individual program responses can coexist with substantial error in how two programs vary together. [Test figure](../../stats/model_tests/model_tests_figuresProgramRelationships.svg) · [Test correlation table](../../stats/model_tests/model_tests_programRelationships.csv)

![Measured and predicted correlations on 27 test pairs](../../stats/model_tests/model_tests_figuresProgramRelationships.png)

## How to read the comparison

Each row pairs two of the four fixed programs. Each column ranks the same gene pairs separately by the two program shifts, then correlates those ranks. Positive values mean activations with a higher response in one program tended to have a higher response in the other. Negative values mean the ranks tended to move in opposite directions. Values close to zero provide little evidence of a monotonic relationship. Some perturbation targets recur across pairs. The interventions change genes and can affect multiple programs, so the six coefficients describe co-response across this screen and do not identify regulatory direction.

## Development and test

On the 104 development pairs the measured glycolytic–erythroid correlation was −0.334, versus −0.201 for the penalized outer-fold predictions. The 27 held-out pairs showed a stronger measured inverse relationship, while all four forecasting methods produced weak inverse relationships. Conversely, the penalized model predicted a stronger positive association between G1/S and glycolytic enzymes (+0.570) than the test RNA showed (+0.233). Signs near zero should be read alongside the actual numbers. [Development correlation table](../../stats/model_fixed/model_fixed_developmentProgramRelationships.csv) · [Development figure](../../stats/model_fixed/model_fixed_developmentFiguresProgramRelationships.svg)

![Measured and predicted correlations on 104 development pairs](../../stats/model_fixed/model_fixed_developmentFiguresProgramRelationships.png)

All six relationships were specified before opening the test labels. Their differences quantify how much of the joint behavior was preserved by otherwise separate program predictors. The embedding study can use these measured relationships as a biological reference, with its own matched observations and score definitions. [Original single-activation graphs](../panel_notes/panel_notes_programCorrelations.md) · [Embedding study design](../embed_notes/embed_notes_coResponseGraphs.md) · [V1 predictive results](score_notes_v1Test.md)
