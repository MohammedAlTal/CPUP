# SHERLOCK comparison

Compare methods under the specified SHERLOCK evaluation.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/bench_sherl/README.md)

## Python modules

| File | Description |
| --- | --- |
| [bench_sherl_programCoverage.py](bench_sherl_programCoverage.py) | Check which frozen markers occur in the SHERLOCK decoder. |
| [bench_sherl_plotSherlockReplay.py](bench_sherl_plotSherlockReplay.py) | Separate the laboratory's reported pooled scores from within-pair checks on local predictions. |
| [bench_sherl_sherlockCli.py](bench_sherl_sherlockCli.py) | Score the SHERLOCK Norman split from compact local profiles or the pinned raw release. |
| [bench_sherl_sherlockContrast.py](bench_sherl_sherlockContrast.py) | Resample pairs together and recompute both pooled correlations from their weighted moments. |
| [bench_sherl_sherlockEvaluate.py](bench_sherl_sherlockEvaluate.py) | Replay the lab split, fit gene-wise ridge on 109 doubles, and score the pooled 22-pair endpoint. |
| [bench_sherl_sherlockExtract.py](bench_sherl_sherlockExtract.py) | Match the lab’s abundance filter, per-cell log₂ transformation and mean control subtraction. |
| [bench_sherl_sherlockSource.py](bench_sherl_sherlockSource.py) | Verify the original files and read only saved numeric output from the lab notebooks. |
