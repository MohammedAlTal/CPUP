# How many local doubles recovered prediction accuracy?

**For glycolysis + G1/S, the first supported 90% recovery took 48 Wessels knockdown pairs when adapting the Norman model and 56 Norman activation pairs in the reverse direction.** In Wessels the point estimate had already crossed at 40. In Norman the first average and supported crossings both occurred at 56. Local-only training gave slightly lower mean error than adaptation at each of the three new budgets in both screens.

![Held-out RNA errors for adaptation, local-only training and raw addition](../../stats/local_adapt/local_adapt_figuresLearningCurve.png)

The upper plots show all tested budgets. The lower plots enlarge the 32–64 range using a separate error scale for each screen. Shading shows the middle 80% of errors across 40 choices of local training set. The dotted line marks 90% of the way from the frozen source model's error to the full-budget local ridge's error. Lower is better. [Editable figure](../../stats/local_adapt/local_adapt_figuresLearningCurve.svg) · [All curve values](../../stats/local_adapt/local_adapt_curves.csv)

## What counts as a local double?

A labeled example is one gene pair with measured RNA for the 30 hidden programs in the destination screen. We evaluated on the same 136 Wessels knockdown pairs or 104 Norman activation pairs across five outer folds. The local training pairs always came from the other four folds. For each evaluation pair, the measured-panel models received the two parent singles and two scores from 13 marker genes in half of the double's cells. The other half supplied the hidden RNA reference. Raw addition used only the parents.

The adapted model started with the frozen source ensemble. Local-only training started with raw addition. Both fitted the same eleven-feature ridge correction to their errors on identical nested training subsets. At zero labels each used its starting forecast. At one label only an offset could be estimated. We froze the original budgets, models and recovery criterion in commit f1a5b4c. The original grid placed both crossings at 64. After seeing that result, we registered the 40-, 48- and 56-pair follow-up in ef7c0ce before fitting it. All 38,400 positions in the training register and all 172,800 pair-error records from the original grid reproduced exactly. Joung and the historical Norman 27 were excluded. [Design](model_plans_localAdaptationProtocol.md) · [Training-pair orderings](../../stats/local_adapt/local_adapt_samplingOrders.csv.gz) · [Previous transfer](model_plans_crossScreenTransferResults.md)

## Held-out prediction error

The entries are standardized mean absolute errors. We averaged the 30 programs and both measurement orientations within each pair, then weighted every evaluation pair equally.

| Destination | Local doubles per fit | Adapted | Local only | Raw addition | Gap recovered by adaptation |
|---|---:|---:|---:|---:|---:|
| Wessels, trained initially in Norman | 0 | 0.901 | 1.045 | 1.045 | 0% |
| | 16 | 0.592 | 0.587 | 1.045 | 71.2% |
| | 32 | 0.520 | 0.516 | 1.045 | 87.7% |
| | 40 | 0.5050 | 0.5018 | 1.045 | **91.2%** |
| | 48 | 0.4960 | 0.4928 | 1.045 | **93.2%** |
| | 56 | 0.4894 | 0.4863 | 1.045 | **94.8%** |
| | 64 | 0.485 | 0.482 | 1.045 | **95.9%** |
| | All 108–109 | 0.469 | 0.467 | 1.045 | 99.4% |
| Norman, trained initially in Wessels | 0 | 0.993 | 0.769 | 0.769 | 0% |
| | 16 | 0.814 | 0.812 | 0.769 | 54.7% |
| | 32 | 0.737 | 0.736 | 0.769 | 78.2% |
| | 40 | 0.7175 | 0.7158 | 0.769 | 84.3% |
| | 48 | 0.7037 | 0.7022 | 0.769 | 88.5% |
| | 56 | 0.6901 | 0.6887 | 0.769 | **92.7%** |
| | 64 | 0.682 | 0.680 | 0.769 | **95.3%** |
| | All 83–84 | 0.668 | 0.666 | 0.769 | 99.5% |

**When did source training help?** In Wessels, adaptation beat local-only training by 0.078, 0.049 and 0.018 at one, two and four labels. By eight labels the difference was within 0.002 and its interval spanned zero. The one-label update itself increased error relative to the frozen source model in both directions. The two fitted models share the same features and functional form. What differs is the starting prediction toward which ridge shrinks the correction.

**When did adaptation beat raw addition?** In Wessels, the source model already beat addition without local labels. In Norman, 32 labels was the first tested budget whose average error fell below addition. Its paired improvement was 0.0314 (95% interval −0.0003 to 0.0643). At 40 labels the improvement was 0.0513 (0.0203 to 0.0834). Both fitted methods beat raw addition on average at all three new budgets in both directions. Across those budgets, adaptation had 0.0031–0.0032 more error than local-only in Wessels and 0.0014–0.0017 more in Norman. [Paired model comparisons](../../stats/local_adapt/local_adapt_contrasts.csv)

## How stable are the recovery budgets?

Recovery measures the fraction of the error gap closed between the frozen source ensemble and the full-budget local ridge. The absolute targets were 0.5101 in Wessels and 0.6989 in Norman. We counted a crossing only if it persisted at all larger tested budgets. We also asked when the simultaneous one-sided 95% lower bound on the recovery margin cleared zero across the expanded grid.

| Destination | First average crossing | First crossing with 95% support | Draws at target with 40 pairs | With 48 pairs | With 56 pairs |
|---|---:|---:|---:|---:|---:|
| Wessels | 40 | **48** | 34/40 | 40/40 | 40/40 |
| Norman | 56 | **56** | 1/40 | 10/40 | 35/40 |

In Wessels, the lower bound on the recovery margin was −0.00065 at 40 and +0.00893 at 48. In Norman it was +0.00060 at 56, just above zero. A supported average can coexist with individual training draws that miss the target, as five did in Norman at 56. After excluding all evaluation pairs sharing any one parent gene, the average crossing stayed at 40 for each of 24 omissions in Wessels and 56 for each of 70 omissions in Norman. These budgets describe the 30 programs averaged together on these existing screens. The exact minimum between tested budgets and the budgets needed on a new screen remain unknown. [Recovery by budget and number of successful training draws](../../stats/local_adapt/local_adapt_recovery.csv) · [Parent-omission checks](../../stats/local_adapt/local_adapt_parentOmission.csv)

For the secondary E2F + G2/M assay, both the average and supported crossings occurred at **32** pairs in Wessels. In Norman the average crossed at **48** and the simultaneous bound crossed at **56**. At 32 Wessels labels its error was 0.508, compared with 0.520 for the original assay. E2F also started with a larger Wessels error (1.045 versus 0.901), so its 90% error target was less stringent (0.518 versus 0.510). An earlier crossing alone cannot establish how many samples the two assays would need to reach an identical absolute error. The curves summarize the 30 programs together. Individual programs can have different data requirements. [Both assays and reference ensembles](../../stats/local_adapt/local_adapt_curves.csv) · [Pair-level errors](../../stats/local_adapt/local_adapt_pairErrors.csv.gz) · [CPU Run All](../../books/trans_score/trans_score_localAdaptation.ipynb)
