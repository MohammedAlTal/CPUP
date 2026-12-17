# Which Norman programs account for the co-response ridge gain?

On the same 104 held-out development pairs, co-response ridge reduced scaled mean absolute error from **0.5430** for the average matched random panel design to **0.5158**, a **5.01%** reduction. **28 of 32** program scores improved. Five accounted for **35.4%** of the net gain, and the overall advantage survived omission of every individual target. [Earlier family comparison](panel_plans_matchedRandomFeatureResults.md) · [Frozen attribution protocol](panel_plans_normanCoresponseAttributionProtocol.md)

![Ranked program error reductions and changes in the overall ridge gain when each target is omitted](../../stats/joint_trace/joint_trace_figuresNormanCoresponseAttribution.png)

The bars show the reduction in prediction error for each RNA score. Whiskers span the lowest and highest gains after omitting one target at a time. Each entry in the histogram is one omitted target. [Vector figure](../../stats/joint_trace/joint_trace_figuresNormanCoresponseAttribution.svg) · [CPU Run All](../../books/genes_ranks/genes_ranks_normanCoresponseAttribution.ipynb)

## Which RNA scores improved most?

| Program | Matched random MAE | Co-response ridge MAE | Share of overall gain |
|---|---:|---:|---:|
| Replication origin licensing (MCM) | 0.6433 | 0.5674 | 8.7% |
| Purine synthesis | 0.5760 | 0.5010 | 8.6% |
| HR/Fanconi DNA repair | 0.7305 | 0.6747 | 6.4% |
| DNA replication fork | 0.4876 | 0.4327 | 6.3% |
| Spliceosome | 0.3401 | 0.2932 | 5.4% |

These five improved in **all five folds** and **all 70 target omissions**. Their 115 measured marker genes are distinct across the five programs. Three of the largest contributions concern preparing, copying or repairing DNA. The other two concern purine synthesis and RNA splicing. The scores measure how accurately marker RNA was predicted. Direct evidence of altered repair, replication or splicing activity would require functional measurements. The ATF4 integrated stress response and pentose phosphate scores had higher error than their matched controls under every omission. [Ranked results for all 32 programs](../../stats/joint_trace/joint_trace_programGains.csv) · [Frozen marker memberships](../../stats/class_input/class_input_normanMemberships.csv)

## Could one target explain the result?

For each of the 70 targets we removed all scored pairs containing it, leaving 94–103 pairs. The original five-fold predictions and the 499 matched gene assignments stayed fixed. The smallest overall reduction was **4.36%** after dropping the nine CEBPE pairs. The largest was **5.55%** after dropping the four IKZF3 pairs. Across all omissions, at most six of the 499 random designs equaled or beat the biological ridge. For individual programs, **25 of 32** retained a positive gain under every omission. This tests dependence of the score on any one target’s evaluated pairs. The subsequent [whole-target holdout](panel_plans_normanWholeTargetResults.md) also withholds the target during panel construction and model training. [All 70 omissions](../../stats/joint_trace/joint_trace_targetOmissions.csv) · [All 2,240 program-by-target results](../../stats/joint_trace/joint_trace_programTargetOmissions.csv.gz)

## How certain is the program ranking?

The average absolute error reduction was **0.0272** scaled units (paired 95% interval **0.0140–0.0403**). The contribution ranking uses absolute reductions because the endpoint contributions then sum to the observed overall gain. Percentage changes relative to each endpoint’s own random baseline are also in the table.

No single endpoint cleared the 5% simultaneous screen across 32 programs. Purine synthesis came closest (maximum-statistic adjusted P = **0.104**). The earlier 5.01% result concerns the average across programs. The named endpoints locate that improvement in these data and are candidates for follow-up. Selection of the co-response family used the preceding comparison. All results here use Norman development outcomes only. Joung remained sealed. [Overall estimate and interval](../../stats/joint_trace/joint_trace_overall.csv) · [Statistical protocol](panel_plans_normanCoresponseAttributionProtocol.md)
