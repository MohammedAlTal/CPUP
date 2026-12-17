# Recovery of nonadditive genes

Evaluate retrieval of gene responses that depart from the additive prediction.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/event_ranks/README.md) · [Analysis notebooks](../../books/event_ranks/README.md)

## Python modules

| File | Description |
| --- | --- |
| [event_ranks_plotRetrievalMethod.py](event_ranks_plotRetrievalMethod.py) | Trace the training partners of a held-out double using only its two measured single profiles. |
| [event_ranks_plotRetrievalTransfer.py](event_ranks_plotRetrievalTransfer.py) | Compare rankers within each labeling rule and isolate the gain from partner weighting. |
| [event_ranks_retrievalArchive.py](event_ranks_retrievalArchive.py) | Recompute extra metrics from archived predictions and validate all published curve coordinates. |
| [event_ranks_retrievalBootstrapAp.py](event_ranks_retrievalBootstrapAp.py) | Evaluate tied-score average precision exactly under whole-pair multiplicities. |
| [event_ranks_retrievalCli.py](event_ranks_retrievalCli.py) | Fit the two screens, reproduce reference curves and export scores and paired diagnostics. |
| [event_ranks_retrievalContrasts.py](event_ranks_retrievalContrasts.py) | Keep repeated evaluations of each pair together when comparing mean split AP. |
| [event_ranks_retrievalFeatures.py](event_ranks_retrievalFeatures.py) | Encode two tail directions with exchangeable parents and grouped, nested feature blocks. |
| [event_ranks_retrievalFigures.py](event_ranks_retrievalFigures.py) | Draw the worked example, benchmark and transfer comparisons as print and editable files. |
| [event_ranks_retrievalFit.py](event_ranks_retrievalFit.py) | Cross-fit the residual features, train one pooled two-tail classifier per ablation and rank queries. |
| [event_ranks_retrievalMemory.py](event_ranks_retrievalMemory.py) | Pool past departures sharing one parent, with the other parent's similarity setting the weight. |
| [event_ranks_retrievalMetrics.py](event_ranks_retrievalMetrics.py) | Score all ranks with tied thresholds and report literal counts at the fixed budget. |
| [event_ranks_retrievalNorman.py](event_ranks_retrievalNorman.py) | Bind archived Norman profiles to the exact five pair partitions used in the paper. |
| [event_ranks_retrievalSensitivity.py](event_ranks_retrievalSensitivity.py) | Stratify performance without refitting or selecting a different candidate. |
| [event_ranks_retrievalSplits.py](event_ranks_retrievalSplits.py) | Fit each original split on whole doubles and construct labels only after issuing predictions. |
| [event_ranks_retrievalTables.py](event_ranks_retrievalTables.py) | Summarize both screens and join published reference results only on the original endpoint. |
