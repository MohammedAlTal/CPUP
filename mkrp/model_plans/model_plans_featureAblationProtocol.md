# What do the difference and product of two single responses add?

## Question and experimental unit

Given the measured RNA effects of activating A alone and B alone, which features improve a forecast for A and B together? Each test case is one gene pair. Its outcomes are the observed shifts of the frozen marker programs in Norman K562 cells. The five original folds partition 104 development pairs from 70 distinct parents. Four folds contain 21 pairs each and the fifth contains 20. A parent may appear in another pair used for training. This design evaluates a new combination of measured singles.

## Measurement and freeze

Choose program membership and primary or sensitivity status using marker biology, identifier mapping, control expression and single-target evidence. Record the endpoint register and gene weights before measuring the development doubles for this analysis. Each response is an equal-weight mean of marker log2 changes in pseudobulk CPM with a 0.05 CPM offset. Use the single-reference control pool S and the development-reference pool D for their respective arms, matching the reference to the lane composition of each condition. The endpoint scale is the root mean square of that program's 105 single-target shifts, floored at 0.05. These singles are available at prediction time. [Original split](../../stats/pairs_split/pairs_split_pairs.csv) · [Single-target measurement](../panel_plans/panel_plans_readingTheMatrices.md)

## Five forecasts on identical pairs

Let a and b be the two parent shifts divided by the endpoint scale. As a concrete example, a = 1 and b = −1 gives a sum of 0, an absolute difference of 2 and a product of −1. The sum alone cannot distinguish those parents from two with zero measured response.

| Forecast | Inputs to the correction |
|---|---|
| Addition | No fitted correction. Predict a + b. |
| Calibrated sum | a + b |
| Sum and difference | a + b and the absolute value of a − b |
| Sum and product | a + b and a × b |
| All three | Sum, absolute difference and product |

Fit a separate ridge regression per program to **observed − (a + b)**, with the observed double shift expressed in the same scaled units as both parents. For each rotation use four folds for fitting and predict the fifth. Center and divide each predictor by its training-fold population standard deviation, using a divisor of one for constant predictors. Minimize mean squared residual error plus 0.1 times the sum of squared slopes. Leave the intercept unpenalized. Add the predicted correction to the original sum. Fix these choices across all models.

## How to read the comparison

1. **Primary error.** Take the absolute prediction error in units of the program's single-response scale. Average across the frozen primary endpoints within each pair, then give each of the 104 pairs equal weight. Report sensitivity endpoints separately. Per-program native log2 errors give a second way to read the magnitude.
2. **Incremental benefit.** First compare the calibrated sum with raw addition. Then compare each richer model with the calibrated sum. A product can capture a curved response to the parents even when its predictive benefit is small. Assigning a molecular mechanism would require independent biological evidence.
3. **Uncertainty.** Use 10,000 paired bootstrap draws of whole pairs with seed 4480 and percentile limits of 2.5% and 97.5%. Resample all endpoints and all methods of a pair together. These intervals describe the observed out-of-fold losses with predictions held fixed. The folds share training data and some pairs share a parent. Also recalculate the contrasts after removing each parent's evaluation pairs in turn to show their influence.
4. **Scope.** Report all four prespecified regressions. Choosing the smallest observed error on these folds is exploratory. An external ranking needs a suitable independent cohort. The historical 27 Norman test outcomes and Joung expression outcomes are outside this experiment.

[Broader nonlinearity plan](model_plans_nonlinearity.md) · [Planning index](../README.md)
