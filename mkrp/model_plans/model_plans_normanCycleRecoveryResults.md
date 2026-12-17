# Which programs explain uncertain cell-cycle recovery in Norman?

**The three mitotic scores pulled the mean away from 90% recovery. HR/Fanconi repair and DNA replication fork contributed the most to uncertainty about that mean.** Both scores helped the group reach its target on average. Removing any one of the seven programs left the primary group's recovery short of joint 95% support.

![Error reduction with adaptation and contributions to mean and variance across seven Norman programs](../../stats/cycle_adapt/cycle_adapt_figuresNormanCycleIntervals.png)

Positive error reductions favor adaptation. Lines span paired 95% intervals. Each program contributes one seventh of its margin to the group mean. [Editable figure](../../stats/cycle_adapt/cycle_adapt_figuresNormanCycleIntervals.svg) · [Original heatmap](../../stats/cycle_adapt/cycle_adapt_figuresNormanCycleRecovery.svg) · [Attribution and omission results](../../stats/cycle_adapt/cycle_adapt_programInfluence.csv)

## The comparison

We applied the frozen Wessels model to the same 104 Norman activation pairs. All twelve local training budgets used the original five held-out pair folds and 40 nested training draws. For each held-out pair the measured panel came from one half of the double's cells and the seven reference RNA scores came from the other half. The adapted rule fitted a local correction to the transferred forecast. Local-only training fitted the identical correction starting from raw parental addition. Raw addition used no local labels. The figure shows the original glycolysis + G1/S panel at the full budget of 83–84 local pairs per fold, where the group first met the recovery target on average. Joung and the historical Norman 27 stayed sealed. [Design frozen in 411bc98](model_plans_normanCycleRecoveryProtocol.md) · [Earlier group result](model_plans_groupAdaptationResults.md)

For each program the target is 90% of the way from the frozen source error to the full-budget local-only error. The group target was **0.78162** and the adapted error was **0.77717**. The mean cleared the target by **0.00445**. The simultaneous lower bound on that margin was **−0.00799** under the original six-group, twelve-budget comparison.

## Model performance and attribution at the full budget

| Hidden RNA program | Adapted | Local only | Raw addition | Program margin | Share of group variance |
|---|---:|---:|---:|---:|---:|
| Homologous recombination / Fanconi repair | 1.0133 | 1.0109 | 1.2361 | +0.01677 | 19.8% |
| DNA replication fork | 0.5543 | 0.5589 | 0.6474 | +0.00893 | 18.8% |
| Chromosome condensation / cohesion | 0.7876 | 0.7830 | 0.8633 | −0.00288 | 13.4% |
| S phase | 0.6566 | 0.6594 | 0.6859 | +0.00936 | 12.9% |
| Kinetochore / spindle checkpoint | 0.6641 | 0.6575 | 0.7324 | −0.00552 | 12.7% |
| G2/M phase | 0.9309 | 0.9254 | 1.0031 | −0.00272 | 12.2% |
| Replication origin licensing / MCM | 0.8334 | 0.8314 | 0.9759 | +0.00722 | 10.2% |

The table gives each program's own margin. The figure divides it by seven to show its additive contribution to the group mean. The largest downward contribution came from the kinetochore/spindle checkpoint score. Its starting source error exceeded the local-only error by just 0.01136, so the target allowed about 0.00114 of excess error. Adaptation finished 0.00666 above local-only. G2/M and chromosome condensation/cohesion also began with small gaps. All three source-to-local gap intervals spanned zero. Some mitotic readouts also share markers. G2/M shares seven retained genes with the kinetochore score and three with the condensation/cohesion score. The estimates account for covariance across paired RNA measurements. They do not establish a cause of the correlated errors. [Retained marker definitions](../../stats/panel_input/panel_input_markerDesign.csv)

Across budgets, S phase reached its own target on average at 64 pairs. Replication origin licensing, the replication fork, and HR/Fanconi repair reached theirs at the full budget. The three mitotic scores never sustained an average crossing. No individual program cleared the joint 95% recovery bound over seven programs and twelve budgets. [All budget curves](../../stats/cycle_adapt/cycle_adapt_programCurves.csv)

Adaptation had lower mean error than raw addition for every program. The paired pointwise 95% intervals supported that improvement for origin licensing, replication fork and HR/Fanconi repair. All seven adapted-versus-local-only intervals included zero. For example, the mean HR/Fanconi error was 0.223 lower than addition (95% interval for the reduction 0.086–0.364) and 0.0024 higher than local-only (adapted minus local interval −0.0108 to +0.0151). These paired model comparisons answer a different question from the simultaneous test of recovering 90% of a small gap. [Full-budget errors and paired intervals](../../stats/cycle_adapt/cycle_adapt_programRecovery.csv)

## What the omission check tells us

HR/Fanconi repair and replication fork together accounted for **38.6% of the bootstrap variance** of the full-budget group margin. This allocation includes their covariance with the other scores. The remaining five programs accounted for 61.4%. When each program was omitted in turn, we recalculated the group's target and the uncertainty bound across all six biological groups and twelve budgets. The most favorable lower bound was **−0.00679** after omitting kinetochore/spindle checkpoint. The least favorable was **−0.00958** after omitting HR/Fanconi, which also supplied the largest positive contribution to the mean. No single omission explained away the uncertain primary result.

With the secondary E2F + G2/M measurement, all seven programs reached their own targets on average at the full budget or earlier. S phase alone reached joint program-level support. The intact group's lower margin was just below zero (−0.00017). Omitting either G2/M or kinetochore/spindle checkpoint shifted that secondary full-budget group bound just above zero. Each omission evaluates a different six-program summary. The original seven-program result remains the primary one. [Both assays' attribution checks](../../stats/cycle_adapt/cycle_adapt_programInfluence.csv)

The seven errors reconstituted the earlier group results across every pair, budget and draw. An independent calculation reproduced all 168 program-omission results. These findings describe the predictability of RNA signatures in the evaluated perturbations. [Fit and input checksums](../../stats/cycle_adapt/cycle_adapt_fitReceipt.json) · [CPU Run All notebook](../../books/trans_score/trans_score_normanCycleRecovery.ipynb)

The [pair-level follow-up](model_plans_normanRepairPairResults.md) ranks the held-out Norman doubles contributing to HR/Fanconi and replication-fork uncertainty and reports how each omission changes the mean and its standard error.
