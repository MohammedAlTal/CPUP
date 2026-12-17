# Graph model evaluation

Compare measured graphs with rewired and no-graph controls on matched outcomes.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/graph_check/README.md)

## Tables

| File | Description |
| --- | --- |
| [graph_check_comparisons.csv](graph_check_comparisons.csv) | Comparisons. Fields include `model`, `comparison`, `n_pairs`, `real_mae`. |
| [graph_check_graphConsensus.csv](graph_check_graphConsensus.csv) | Graph consensus. Fields include `dataset`, `source`, `target`, `sign`. |
| [graph_check_heldRealEdges.csv](graph_check_heldRealEdges.csv) | Held real edges. Fields include `outer_fold`, `graph`, `source`, `target`. |
| [graph_check_heldSignCheck.csv](graph_check_heldSignCheck.csv) | Held sign check. Fields include `outer_fold`, `graph`, `n_held_pairs`, `n_edges`. |
| [graph_check_modelScores.csv](graph_check_modelScores.csv) | Model scores. Fields include `graph`, `ridge`, `ensemble`, `dataset`. |
| [graph_check_outerRewiringAudit.csv](graph_check_outerRewiringAudit.csv) | Outer rewiring audit. Fields include `dataset`, `outer_fold`, `graph`, `n_edges`. |
| [graph_check_pairErrors.csv](graph_check_pairErrors.csv) | Pair errors. Fields include `pair_id`, `development_fold`, `graph`, `ridge`. |
| [graph_check_parentOmission.csv](graph_check_parentOmission.csv) | Parent omission. Fields include `model`, `comparison`, `omitted_parent`, `n_pairs`. |
| [graph_check_programGroups.csv](graph_check_programGroups.csv) | Program groups. Fields include `model`, `comparison`, `endpoint_group`, `absolute_gain`. |
| [graph_check_relationships.csv](graph_check_relationships.csv) | Relationships. Fields include `graph`, `model`, `input_half`, `view`. |

## Figures

| Figure | Formats |
| --- | --- |
| Graph comparison | [PNG](graph_check_figuresGraphComparison.png) · [SVG](graph_check_figuresGraphComparison.svg) |
| Norman program graph | [PNG](graph_check_figuresNormanProgramGraph.png) · [SVG](graph_check_figuresNormanProgramGraph.svg) |
| Wessels program graph | [PNG](graph_check_figuresWesselsProgramGraph.png) · [SVG](graph_check_figuresWesselsProgramGraph.svg) |
