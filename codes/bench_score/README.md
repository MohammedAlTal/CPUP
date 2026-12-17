# Published benchmark comparison

Score methods under the benchmark’s own data definitions and evaluation protocol.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/bench_score/README.md) · [Analysis notebooks](../../books/bench_score/README.md)

## Python modules

| File | Description |
| --- | --- |
| [bench_score_benchmarkArchive.py](bench_score_benchmarkArchive.py) | Verify author and journal artifacts, then decode the original R objects and score sheets. |
| [bench_score_benchmarkCli.py](bench_score_benchmarkCli.py) | Reproduce the gene-level comparison from the compact input or directly from the original archive. |
| [bench_score_benchmarkDiagnostics.py](bench_score_benchmarkDiagnostics.py) | Measure how much simple calibration explains and resample all appearances of each pair together. |
| [bench_score_benchmarkEvaluate.py](bench_score_benchmarkEvaluate.py) | Fit on 62 training doubles per split and check every available reference score before ranking. |
| [bench_score_benchmarkExtract.py](bench_score_benchmarkExtract.py) | Extract condition profiles and archived forecasts on the 1,000 control-ranked genes. |
| [bench_score_benchmarkGeneRidge.py](bench_score_benchmarkGeneRidge.py) | Reuse the fixed v1 correction separately for every gene, with no query outcomes. |
| [bench_score_benchmarkInteractionScores.py](bench_score_benchmarkInteractionScores.py) | Compare gene-wise nonadditivity rankings with the archived Figure 1c curves. |
| [bench_score_benchmarkInteractions.py](bench_score_benchmarkInteractions.py) | Rebuild Figure 1c reference curves or replay the extra gene-wise ridge entry offline. |
| [bench_score_benchmarkMetrics.py](bench_score_benchmarkMetrics.py) | Score each pair by expression distance and correlation after subtracting the control. |
| [bench_score_benchmarkRanking.py](bench_score_benchmarkRanking.py) | Rank mean per-condition distances and signed correlations in the original evaluation population. |
| [bench_score_benchmarkRecall.py](bench_score_benchmarkRecall.py) | Follow the published recall envelope, including averaging repeated FDP coordinates. |
| [bench_score_benchmarkSource.py](bench_score_benchmarkSource.py) | Compare the two journal panels and return their common pair-level score records. |
| [bench_score_plotBenchmarkGain.py](bench_score_plotBenchmarkGain.py) | Decompose distance gains and show direction agreement separately on the same five splits. |
| [bench_score_plotBenchmarkScorecard.py](bench_score_plotBenchmarkScorecard.py) | Give the local task and published task separate ranks, endpoints and axes. |
| [bench_score_plotRetrievalBenchmark.py](bench_score_plotRetrievalBenchmark.py) | Compare mean ranking performance with the original recall operating points on the same splits. |

## Reproduce the 32-program comparison

From the repository root, run these two commands to score the archived profiles and redraw Figure 4.

```sh
python codes/bench_score/bench_score_compareProgramMethods.py
python codes/bench_score/bench_score_plotProgramBenchmark.py
```

| File | Role |
| --- | --- |
| [compareProgramMethods](bench_score_compareProgramMethods.py) | Summarize the five matched splits and estimate uncertainty by resampling pairs. |
| [scoreProgramSplit](bench_score_scoreProgramSplit.py) | Score each forecast against the same program measurements on one split. |
| [fitProgramForecasts](bench_score_fitProgramForecasts.py) | Fit calibrated sum and ridge from the 62 training doubles in each split. |
| [plotProgramBenchmark](bench_score_plotProgramBenchmark.py) | Draw labeled bars for the 32-program errors and the gene-level SHERLOCK comparison. |
| [freezeProgramProfiles](bench_score_freezeProgramProfiles.py) and [projectProgramProfiles](bench_score_projectProgramProfiles.R) | Verify the two original RDS files and project the condition profiles onto the shared markers. To rebuild the compact input, pass `--archive-dir` and the directory containing the downloaded RDS files to the first command. |
