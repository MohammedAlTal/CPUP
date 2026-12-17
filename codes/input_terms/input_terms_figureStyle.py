"""Figure labels shared by the Norman feature comparisons."""

from matplotlib.colors import LinearSegmentedColormap


MODEL_LABELS = {
    "addition": "Raw addition",
    "sum": "Calibrated sum",
    "sum_difference": "Sum + difference",
    "sum_product": "Sum + product",
    "sum_difference_product": "All three terms",
}
EXTRA_TERMS = {
    "sum_difference": "+ Difference",
    "sum_product": "+ Product",
    "sum_difference_product": "+ Both",
}
INK = "#182e3b"
MUTED = "#435762"
GRID = "#d8e1df"
DIVERGING = LinearSegmentedColormap.from_list("error_gain", ["#af482f", "#fff7ed", "#20786d"])
FIGURE_STYLE = {
    "font.family": "DejaVu Sans",
    "font.size": 11,
    "text.color": INK,
    "axes.labelcolor": MUTED,
    "xtick.color": MUTED,
    "ytick.color": INK,
    "svg.fonttype": "none",
    "svg.hashsalt": "norman-program-feature-ablation",
}
