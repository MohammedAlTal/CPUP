"""Plot labels, colors and typography shared by the K562 measurement figures."""

PANEL_LABELS = {
    "g1s_replication": "G1/S replication",
    "mhci_loading": "MHC-I loading",
    "glycolytic_enzymes": "Glycolytic enzymes",
    "erythroid_output": "Erythroid output",
    "cytokine_components": "Cytokine components",
}
PANEL_COLORS = {
    "g1s_replication": "#356a9b",
    "mhci_loading": "#007f72",
    "glycolytic_enzymes": "#a05a19",
    "erythroid_output": "#8d4775",
    "cytokine_components": "#67737b",
}
INK = "#172c38"
MUTED = "#4d616c"
FAINT = "#d9e2e5"
FIGURE_STYLE = {
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.labelcolor": INK,
    "axes.edgecolor": FAINT,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.titlecolor": INK,
    "xtick.color": MUTED,
    "ytick.color": INK,
    "text.color": INK,
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "svg.hashsalt": "cdse-single-response-v1",
    "svg.fonttype": "none",
}
