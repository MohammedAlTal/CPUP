# Published benchmark comparison

Score methods under the benchmark’s own data definitions and evaluation protocol.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/bench_score/README.md) · [Analysis notebooks](../../books/bench_score/README.md)

## Documents

| File | Description |
| --- | --- |
| [bench_score_lICENSE.md](bench_score_lICENSE.md) | MIT License. |

## Tables

| File | Description |
| --- | --- |
| [bench_score_contrasts.csv](bench_score_contrasts.csv) | Contrasts. Fields include `metric`, `first`, `second`, `mean_difference`. |
| [bench_score_diagnosticScores.csv](bench_score_diagnosticScores.csv) | Diagnostic scores. Fields include `seed`, `perturbation`, `train`, `method`. |
| [bench_score_diagnostics.csv](bench_score_diagnostics.csv) | Diagnostics. Fields include `method`, `l2`, `pearson_delta`. |
| [bench_score_interactionCurves.csv](bench_score_interactionCurves.csv) | Interaction curves. Fields include `method`, `fdp`, `tpr`, `rank`. |
| [bench_score_publishedCurves.csv](bench_score_publishedCurves.csv) | Published curves. Fields include `method`, `fdp`, `tpr`. |
| [bench_score_publishedScores.csv](bench_score_publishedScores.csv) | Published scores. Fields include `seed`, `method`, `perturbation`, `train`. |
| [bench_score_ranking.csv](bench_score_ranking.csv) | Ranking. Fields include `method`, `label`, `source`, `n_rows`. |
| [bench_score_scores.csv](bench_score_scores.csv) | Scores. Fields include `seed`, `method`, `perturbation`, `train`. |
| [bench_score_splitRanking.csv](bench_score_splitRanking.csv) | Split ranking. Fields include `seed`, `method`, `label`, `source`. |
| [bench_score_splits.csv](bench_score_splits.csv) | Splits. Fields include `seed`, `perturbation`, `train`. |

## Data arrays and models

| File | Description |
| --- | --- |
| [bench_score_profiles.npz](bench_score_profiles.npz) | Profiles. Arrays include `condition`, `genes`, `expression`. |

## Settings, records and references

| File | Description |
| --- | --- |
| [bench_score_archiveAudit.json](bench_score_archiveAudit.json) | Archive audit. Records the inputs, settings or checks saved for this calculation. |
| [bench_score_interactionAudit.json](bench_score_interactionAudit.json) | Interaction audit. Records the inputs, settings or checks saved for this calculation. |

## Forecasts for 32 cell programs

We projected every method onto the same 32 marker lists. The RNA values come from the authors’ normalized expression profiles. The cohort and comparison methods follow the published benchmark. Program errors, including the two CPUP fits, are our extension. The public archive is available through [Zenodo](https://doi.org/10.5281/zenodo.16092690).

| File | Contents |
| --- | --- |
| [Program audit](bench_score_programAudit.json) | Archive and gene-nomenclature sources, input checksums, scoring definitions and coverage. |
| [Method ranking](bench_score_programRanking.csv) | Mean scaled errors for each method across 32 programs, the 31 programs with variable scores, and the 26 with all markers variable. |
| [Split errors](bench_score_programSplits.csv) · [Per-program errors](bench_score_programScores.csv) | Scores by evaluation split or by individual program. |
| [Paired comparisons](bench_score_programContrasts.csv) | Bootstrap differences relative to addition and the calibrated sum, grouped by perturbation pair across splits. |
| [Program coverage](bench_score_programCoverage.csv) · [Marker mapping](bench_score_programMarkerMapping.csv) · [Verified aliases](bench_score_programAliases.csv) | Gene identifiers, matched archive names and markers with variation in the released data. |
| [Compact profiles](bench_score_programProfiles.npz) | Measured conditions and released model forecasts projected onto the program markers for each split. |
