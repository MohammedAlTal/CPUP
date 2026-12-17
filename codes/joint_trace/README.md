# Contributions to co-response gain

Identify which Norman programs and perturbation targets contribute to the co-response result.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/joint_trace/README.md)

## Python modules

| File | Description |
| --- | --- |
| [joint_trace_maxStatistic.py](joint_trace_maxStatistic.py) | Standardize each program across assignments and compare its observed gain with joint random maxima. |
| [joint_trace_package.py](joint_trace_package.py) | Attribute the Norman co-response ridge gain on fixed development folds. |
| [joint_trace_plotProgramAttribution.py](joint_trace_plotProgramAttribution.py) | Rank Norman program gains and show their sensitivity to each omitted target. |
| [joint_trace_replayProgramLosses.py](joint_trace_replayProgramLosses.py) | Reproduce endpoint-level ridge losses using the registered Norman pairs and matched gene draws. |
| [joint_trace_reviewNormanCoresponse.py](joint_trace_reviewNormanCoresponse.py) | Replay and attribute the matched co-response ridge gain on Norman development pairs. |
| [joint_trace_summarizeAttribution.py](joint_trace_summarizeAttribution.py) | Attribute the Norman co-response ridge advantage to its scored programs and check parent omissions. |
| [joint_trace_targetOmissions.py](joint_trace_targetOmissions.py) | Remove every held-out pair containing each target and rescore the same biological and matched fits. |
