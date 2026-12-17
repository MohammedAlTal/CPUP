"""Colors and labels shared by the program relationship and target profile figures."""

from .response_figure_style import INK, MUTED, PANEL_LABELS

SERIES = {
    "measured": ("RNA", "#087E83"),
    "pca": ("PCA", "#3768AE"),
    "scgpt": ("scGPT", "#83428F"),
}
NEGATIVE = "#A74426"
POSITIVE = "#13737C"
GRID = "#D8E1E4"
NODES = {
    "g1s_replication": ("G1/S\nreplication", "#EDF4FE", "#3D6BA8"),
    "mhci_loading": ("MHC-I\nloading", "#E3F5EF", "#20805F"),
    "glycolytic_enzymes": ("Glycolytic\nenzymes", "#FFF2D7", "#966823"),
    "erythroid_output": ("Erythroid\noutput", "#F9E9F4", "#9B527F"),
}
