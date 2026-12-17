# Which Norman pairs contribute most to HR/Fanconi and replication-fork uncertainty?

**DLX2 + ZBTB10 and CDKN1A + CDKN1C were the two largest contributors for both programs.** At the full local training budget, the two pairs together accounted for 29.8% of the sampling variance in the HR/Fanconi recovery margin and 33.0% in the DNA replication-fork margin. Both pairs helped average recovery. Their unusually favorable margins meant that their representation among the scored pairs affected how much average recovery we observed.

![Each program’s variance share and signed margin differences for eight influential Norman pairs](../../stats/pairs_trace/pairs_trace_figuresNormanRepairPairBars.png)

Bars show the share of each program’s variance for pairs in either program’s top five. The outer columns give each pair’s margin minus its fold average. [Editable bar chart](../../stats/pairs_trace/pairs_trace_figuresNormanRepairPairBars.svg) · [Original heatmap](../../stats/pairs_trace/pairs_trace_figuresNormanRepairPairs.svg) · [All 104 pairs and budgets](../../stats/pairs_trace/pairs_trace_pairInfluence.csv)

| Rank | HR/Fanconi repair | Variance share | DNA replication fork | Variance share |
|---:|---|---:|---|---:|
| 1 | DLX2 + ZBTB10 | 15.1% | CDKN1A + CDKN1C | 18.1% |
| 2 | CDKN1A + CDKN1C | 14.7% | DLX2 + ZBTB10 | 14.9% |
| 3 | MAP2K3 + MAP2K6 | 4.5% | MAP2K6 + SPI1 | 8.2% |
| 4 | AHR + FEV | 3.4% | CEBPE + SET | 7.4% |
| 5 | ETS2 + IKZF3 | 3.3% | CDKN1B + CDKN1C | 3.9% |
| | **Top five combined** | **41.0%** | **Top five combined** | **52.6%** |

## What an influential pair did

DLX2 + ZBTB10 illustrates the difference between recovering accuracy and achieving a small absolute error. For HR/Fanconi, its frozen Wessels forecast had standardized absolute error 7.241 on the Norman double. Adaptation reduced it to 5.086, a little below local-only training at 5.245. That produced an unusually favorable recovery margin even though the final error was large. For CDKN1A + CDKN1C, adaptation reduced replication-fork error from 2.417 to 0.152, compared with 0.317 for local-only training and 1.254 for raw addition.

Omitting CDKN1A + CDKN1C from scoring reduced the estimated replication-fork margin by 0.00351, from 0.00893 to 0.00542, and its standard error by 9.5%. An influential pair can also act in the opposite direction. CEBPE + SET fell below its fold's average fork margin. Omitting it *increased* the mean by 0.00225. Across all 104 single-pair omissions, the average margin stayed positive for both programs (HR/Fanconi 0.01329–0.01865, fork 0.00542–0.01118). The earlier seven-program group's mean also stayed positive. These are sensitivity checks on the mean and its standard error. The previously reported uncertainty about joint 90% recovery remains. [Component errors and omission results](../../stats/pairs_trace/pairs_trace_pairInfluence.csv) · [Seven-program result](model_plans_normanCycleRecoveryResults.md)

## How stable were the rankings?

The fork's top five was relatively stable. Four of the five full-budget pairs also appeared at 56 local training pairs, and four appeared at 64. Three reappeared when the E2F + G2/M panel replaced glycolysis + G1/S at full budget. For HR/Fanconi the corresponding overlaps were zero, two and two. The full-budget ranking describes a particular measured panel and amount of local training. It does not rank the biological strength of the perturbations. [All budgets and both assays](../../stats/pairs_trace/pairs_trace_pairInfluence.csv)

## How the calculation connects to the preceding result

We used the 104 Norman development doubles, their original five folds, the archived predictions and 40 nested training draws. The primary result uses the 13-marker glycolysis + G1/S panel at 83–84 local training pairs per fold. The full-budget predictions are the same in each draw because every eligible training pair is used. At smaller budgets we averaged errors over the registered draws *before* calculating evaluation-pair influence. The paired cell views and hidden program definitions are those of the preceding analysis. Joung and the historical 27 Norman pairs stayed sealed. [Protocol registered in 04ff7bb](model_plans_normanRepairPairProtocol.md)

A pair's recovery margin is its 90% error target minus its adapted error. The target equals 10% of its frozen source error plus 90% of its full-budget local-only error. We centered each margin on the mean of its original evaluation fold. Squaring these deviations and dividing by their sum gives the percentage of that program's fold-stratified sampling variance attributable to each pair. The exact and 4,000-resample standard errors agreed closely (HR/Fanconi 0.00850 versus 0.00852, fork 0.00787 versus 0.00778). Each omission preserves the original fold weights and keeps model fits fixed. Pairs can share perturbed genes. The sampling uncertainty describes these fitted RNA predictions on these evaluation pairs.

The preceding report asked which *programs* contribute to the variance of the seven-program average. The bar chart shows which *pairs* contribute to variance *within* each of the two programs. The tables also give the signed pair contributions to the group variance. Summed across all pairs, the exact group-variance allocations were 19.44% through HR/Fanconi and 18.87% through replication fork. The earlier finite-bootstrap estimates were 19.84% and 18.77%. [Exact and bootstrap checks](../../stats/pairs_trace/pairs_trace_varianceChecks.csv) · [CPU Run All notebook](../../books/trans_score/trans_score_normanRepairPairs.ipynb)
