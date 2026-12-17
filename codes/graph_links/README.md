# Estimating program links

Estimate edges used by the graph-regularized cross-panel model.

[Analysis code](../README.md) · [Repository guide](../../README.md)

## Python modules

| File | Description |
| --- | --- |
| [graph_links_crossHalfGraph.py](graph_links_crossHalfGraph.py) | Keep strong sign-consistent cross-half links nominated by either endpoint. |
| [graph_links_graphBank.py](graph_links_graphBank.py) | Build one training-only program graph followed by independently rewired signed controls. |
| [graph_links_graphDiagnostics.py](graph_links_graphDiagnostics.py) | Verify the matched graph constraints and report actual signed and unsigned edge turnover. |
| [graph_links_markerEligible.py](graph_links_markerEligible.py) | Allow an unordered program pair only when the retained gene IDs are disjoint. |
| [graph_links_package.py](graph_links_package.py) | Training-only program associations and matched signed-degree graph controls. |
| [graph_links_rewireSigned.py](graph_links_rewireSigned.py) | Switch equal-sign edges without changing signed degree, weight inventory or eligibility. |
| [graph_links_signedLaplacian.py](graph_links_signedLaplacian.py) | Form the signed Laplacian with mean weighted degree one, retaining isolated programs. |
