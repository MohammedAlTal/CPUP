# Program scores for expression, PCA and scGPT

This optional figure asks whether PCA and frozen scGPT retain the relationships between programs that respond to the same single-gene activations in K562. Each edge measures how two programs vary together across activation targets. Activating one gene can change both programs through parallel pathways, so the figure uses undirected edges. The ensemble's held-out pair predictions remain the primary result.

## What to borrow from SHERLOCK

SHERLOCK moves one latent coordinate in both directions around control-cell backgrounds, decodes each state into expression, and scores the resulting gene signature against a marker set. This gives a **program interpretation for a latent direction**. The authors separately average standardized, control-centered marker shifts to estimate **program responses for individual perturbations** and check split-half reproducibility. Their decoder was trained with their representation. For a frozen scGPT cell vector, fit a readout using measured program scores as training targets. [SHERLOCK factor interpretation](https://www.biorxiv.org/content/10.64898/2026.09.25.754573v1.full#sec-43) · [SHERLOCK perturbation responses](https://www.biorxiv.org/content/10.64898/2026.09.25.754573v1.full#sec-44)

## Fix the observations and scores

The original K562 dictionary provided six candidates. Use the four signed-off primary panel IDs and resolved symbols from the versioned definition across all representations. Report any exploratory panel results separately. Save one barcode selection for every representation. As a proposed compute cap, sample up to 64 cells per eligible single target and 1,000 controls from the S pool, sampled with seed 4483 and stratified by lane. Split sampled controls once within each lane and construct into disjoint fitting and reference halves. This branch uses only measured singles and controls. [Panel and score definitions](../panel_notes/panel_notes_responseScoring.md)

Use a fixed background of uniquely resolved gene symbols shared by the dataset and checkpoint vocabulary. Use the same ordered gene symbols for pyUCell scoring and for lookup in the scGPT vocabulary. Record each panel's marker coverage before scoring. On cell-by-gene counts, use CPU pyUCell 0.8.0 with rank cap 1,500, average ties, one worker and fixed marker lists. Verify all retained markers are represented. This gives a measured per-cell rank score. Its average change across cells is a different endpoint from the core experiment's lane-weighted pseudobulk marker shifts. [pyUCell scoring implementation](https://github.com/carmonalab/pyucell/blob/v0.8.0/src/pyucell/scoring.py)

[Draft map](../README.md) · [Comparing program co-response graphs](embed_notes_coResponseGraphs.md) · [Biological review and recommended markers](../panel_notes/panel_notes_biologicalReview.md)
