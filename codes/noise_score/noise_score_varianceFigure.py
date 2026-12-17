from matplotlib.figure import Figure
from matplotlib.lines import Line2D

from .response_figure_style import INK, MUTED, FAINT


FIXED = "#2464B8"
VARIABLE = "#008171"
ORANGE = "#C14E24"
PURPLE = "#7442A7"


def variance_figure(title, subtitle, height=5.65):
    """Frame a labeled comparison with a consistent title, cohort description and divider."""
    figure = Figure(figsize=(11.6, height), facecolor="white")
    figure.text(.037, .917, title, size=16.6, color=INK, weight="bold")
    figure.text(.038, .854, subtitle, size=10.2, color=MUTED)
    figure.add_artist(Line2D([.037, .965], [.812, .812], transform=figure.transFigure, color=FAINT, lw=1))
    return figure
