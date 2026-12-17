# Prediction errors, uncertainty and figures

For each model, let $y_{ik}$ and $\hat y_{ik}$ be the observed and predicted shifts in native log₂ units on held-out pair $i$ for approved primary endpoint $k$. Let $s_k$ be that endpoint’s fixed singles-derived scale, $I$ the set of test pairs and $K$ the set of approved primary endpoints. The primary **standardized MAE** weights programs equally within each pair and then weights pairs equally.

$$
\mathrm{MAE}_{\mathrm{std}} = \frac{1}{|I|}\sum_{i\in I}\frac{1}{|K|}\sum_{k\in K}\frac{|y_{ik}-\hat y_{ik}|}{s_k}.
$$

The signed-off denominator is $|K|=4$. Keep the exploratory cytokine readout, individual descriptive markers and alternate panel definitions out of the primary metric. Show each primary program's native log₂ MAE alongside both denominators. Training uses squared loss to estimate weights. MAE measures typical predictive error and gives extreme mistakes less influence. [Panel decision](../panel_notes/panel_notes_panelDecision.md)

| Output | What the reader can decide |
|---|---|
| All seven models with standardized MAE on the same test set | Can the ensemble beat addition **and** the unblended correction model? Is program-specific weighting useful compared with one shared weight? |
| One horizontal bar per named gene pair, ordered by additive error minus ensemble error and centered on zero | Positive values favor the ensemble. Pair labels show which combinations account for the average advantage. |
| Per-program native error, fitted weights and split-half repeatability | Which measurements support a correction? Does a high weight come with a visible gain on held-out data? |

Rank the models on the prespecified primary metric. Give the mean paired error advantage against addition and the correction model separately, plus the fraction of pairs improved. As a sensitivity summary, resample the held-out pair rows together across models 2,000 times with seed 4482 and show the 2.5th and 97.5th percentiles of the paired mean. Pairs share parents and come from one pooled screen, so these are descriptive intervals conditional on this cohort. Also recompute the mean after removing the test pairs incident to each parent in turn. Report the range and remaining pair counts. This exposes gains driven by one frequently used parent.

[Draft map](../README.md) · [Holding out complete gene pairs](score_notes_pairSplit.md) · [Sensitivity checks and interpretation](score_notes_sensitivityChecks.md)
