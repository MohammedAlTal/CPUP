# Five-family comparison

Compare the families on a common set of hidden RNA outcomes.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/class_score/README.md)

## Python modules

| File | Description |
| --- | --- |
| [class_score_compareLeaders.py](class_score_compareLeaders.py) | Compare paired ensemble errors for the two leading families and omit all pairs containing each parent. |
| [class_score_familyCounts.py](class_score_familyCounts.py) | Count supplied, control-qualified and anchor-disjoint panels before viewing model errors. |
| [class_score_featureReliability.py](class_score_featureReliability.py) | Summarize disjoint parent-cell agreement of the actual masked family inputs and training PCA variance. |
| [class_score_package.py](class_score_package.py) | Summaries and paired comparisons for program family forecasts. |
| [class_score_pairErrors.py](class_score_pairErrors.py) | Verify fold and outcome alignment, then average scale-adjusted errors over endpoints within each pair. |
| [class_score_panelErrors.py](class_score_panelErrors.py) | Summarize held-out errors for each native program and common RNA endpoint. |
| [class_score_plotFamilyForecasts.py](class_score_plotFamilyForecasts.py) | Show common-outcome gains over addition and over the same model using the anchor alone. |
| [class_score_rankMetrics.py](class_score_rankMetrics.py) | Estimate family MAE, paired gains and uncertainty, keeping own-panel tasks separate. |
| [class_score_replayCoreEnsemble.py](class_score_replayCoreEnsemble.py) | Replay the original Wessels v1 training code and compare each common-anchor core forecast. |
| [class_score_reviewFamilies.py](class_score_reviewFamilies.py) | Build ranked comparisons on common RNA outcomes and separate expanded-panel performance summaries. |
| [class_score_validateAnchors.py](class_score_validateAnchors.py) | Check native outcomes and baselines against released measurements from the earlier 32-program experiments. |
