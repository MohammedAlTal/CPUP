# Which K562 programs respond together?

Each node in the five network figures is a **scored RNA program**. Each edge compares two programs across the same 105 single-gene activations. For each activated gene, take its two measured shifts relative to lane-matched controls. Rank the 105 shifts separately for each program and correlate those ranks using Spearman’s ρ. Each activation contributes once. [Underlying single-activation scores](../../stats/genes_shift/genes_shift_responses.csv) · [Plotted program correlations](../../stats/score_links/score_links_programCorrelations.csv)

For example, activations that rank higher for glycolytic enzyme RNA also tend to rank higher for G1/S replication (ρ = +0.538) and lower for erythroid output (ρ = −0.464). An edge can arise when the activated gene influences both programs or changes which cell states are sampled. Its direction of regulation remains unresolved.

## One figure per panel

The ring marks the program named in the title. Each primary figure shows its three primary peers, including correlations near zero. The exploratory cytokine figure shows its relationship with all four primary scores. Solid lines mark positive correlations, dashed lines mark negative correlations, and width reflects absolute ρ. The same program occupies the same position across the primary figures.

| Panel | What the plot compares | View or download |
|---|---|---|
| G1/S replication | Program score with three other primary scores | [SVG](../../stats/score_links/score_links_figuresG1sReplication.svg) · [PNG](../../stats/score_links/score_links_figuresG1sReplication.png) |
| MHC-I assembly and loading | Program score with three other primary scores | [SVG](../../stats/score_links/score_links_figuresMhciLoading.svg) · [PNG](../../stats/score_links/score_links_figuresMhciLoading.png) |
| Glycolytic enzymes | Program score with three other primary scores | [SVG](../../stats/score_links/score_links_figuresGlycolyticEnzymes.svg) · [PNG](../../stats/score_links/score_links_figuresGlycolyticEnzymes.png) |
| Erythroid output | Program score with three other primary scores | [SVG](../../stats/score_links/score_links_figuresErythroidOutput.svg) · [PNG](../../stats/score_links/score_links_figuresErythroidOutput.png) |
| Cytokine components and feedback | Exploratory program score with four primary scores | [SVG](../../stats/score_links/score_links_figuresCytokineComponents.svg) · [PNG](../../stats/score_links/score_links_figuresCytokineComponents.png) |
| Complement-associated and cell-surface transcripts | Each of five marker responses with four primary scores | [SVG](../../stats/score_links/score_links_figuresComplementSurface.svg) · [PNG](../../stats/score_links/score_links_figuresComplementSurface.png) |
| Hematopoietic regulators | Each of six marker responses with four primary scores | [SVG](../../stats/score_links/score_links_figuresHematopoieticRegulators.svg) · [PNG](../../stats/score_links/score_links_figuresHematopoieticRegulators.png) |

The last two panels have individual-gene readouts under the signed-off definition. Each has its own labeled heatmap so you can see when genes in the same set behave differently. For example, across activations, TAL1 has a positive rank association with erythroid output (+0.623), while GATA2 has a negative association (−0.274). Averaging those regulators would conceal that distinction. [Panel decision](panel_notes_panelDecision.md) · [Plotted marker correlations](../../stats/score_links/score_links_markerToProgram.csv)

The earlier hub-and-spoke drawing documents **which transcripts enter a score**. Its edges come from the panel definition. The edges in the new program networks come from the observed expression responses. These are condition-level RNA measurements in K562. The proposed comparison of raw per-cell scores with PCA and scGPT readouts is a separate question. [Marker membership diagram](../../stats/genes_shift/genes_shift_figuresPanelMembership.svg) · [Representation comparison design](../embed_notes/embed_notes_coResponseGraphs.md)

The standalone notebook displays each of the seven figures separately. It uses the saved single-response measurements and includes a compact copy for a run outside the project folder. The source-tree command is `PYTHONPATH=src python3 -m cdse_panel.program_graph_cli`. [Run-all notebook](../../books/score_links/score_links_k562ProgramCorrelations.ipynb) · [Figure manifest](../../stats/score_links/score_links_manifest.json) · [Draft map](../README.md)
