import pandas as pd
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

from .ensemble_display import MODEL_LABELS
from .response_figure_style import INK, MUTED


def plot_benchmark_scorecard(root):
    """Give the local task and published task separate ranks, endpoints and axes."""
    local = pd.read_csv(root / "results/v1_test/model-metrics.csv").query("panel_id == 'all_primary'").sort_values("rank")
    journal = pd.read_csv(root / "results/published_benchmark/ranking.csv").sort_values("l2_rank")
    fig = Figure(figsize=(14.6, 8.5))
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 14.6), ylim=(0, 8.5))
    ax.axis("off")
    blue, teal, gold = "#2555A3", "#007965", "#A15609"
    ax.text(.48, 7.89, "Two Norman evaluations, two separate rankings", fontsize=23, weight="bold")
    ax.text(.5, 7.48, "Both use measured single activations. The endpoints, held-out pairs and error units differ.", fontsize=13, color=MUTED)
    ax.plot([6.76]*2, [1.13, 7.05], color="#CAD8E2", lw=1)
    for left, right, color, header, detail in [
        (.5, 6.4, blue, "A    Our four-program test", "27 locked pairs   /   Standardized mean absolute error"),
        (7.12, 14.1, teal, "B    Published 1,000-gene task", "5 splits × 62 held-out pairs   /   122 distinct pairs")]:
        ax.add_patch(Rectangle((left, 6.91), right-left, .045, color=color))
        ax.text(left, 6.52, header, fontsize=16, color=color, weight="bold")
        ax.text(left, 6.18, detail, fontsize=10.6, color=MUTED)
    for x, label in [(.5,"Rank"), (1.12,"Method"), (5.52,"MAE ↓"), (7.12,"Rank"), (7.76,"Method"),
                     (11.27,"Mean L2 ↓"), (12.93,"Pearson Δ ↑")]:
        ax.text(x, 5.72, label, fontsize=10, color=MUTED, weight="bold")
    for block, data in enumerate([local, journal]):
        for i, row in enumerate(data.itertuples()):
            x, end, y = (7.12, 14.12, 5.32 - i*.394) if block else (.5, 6.39, 5.32 - i*.394)
            name = row.method if block else row.model
            top = name in ("ridge", "cdse_ridge")
            ref = name in ("addition", "additive_model")
            c = (teal if block else blue) if top else (gold if ref else INK)
            if top or ref:
                ax.add_patch(Rectangle((x-.06, y-.17), end-x+.12, .365,
                                       fc=("#D9F3EC" if block else "#E1ECFF") if top else "#FFF0D7"))
            weight = "bold" if top or ref else "normal"
            ax.text(x+.2, y, str(i+1), color=c, ha="center", va="center", weight=weight, fontsize=11)
            label = row.label if block else MODEL_LABELS[name]
            ax.text(x+.63, y, label, va="center", fontsize=11.2, color=c, weight=weight)
            score = row.l2 if block else row.standardized_mae
            start, width = (9.99, 1.24) if block else (3.92, 1.5)
            ax.add_patch(Rectangle((start, y-.06), width, .12, fc="#E1E8EB"))
            ax.add_patch(Rectangle((start, y-.06), width*score/(12.5 if block else 1.3), .12,
                                   fc=c if ref or top else "#849EAF"))
            ax.text(12.24 if block else 6.16, y, f"{score:.4f}", va="center", ha="right", fontsize=11,
                    weight=weight, color=c)
            if block:
                ax.text(13.95, y, f"{row.pearson_delta:.5f}" if pd.notna(row.pearson_delta) else "undefined",
                        ha="right", va="center", fontsize=11, color=c, weight=weight)
    a = local.set_index("model").standardized_mae
    b = journal.set_index("method").l2
    ax.text(.5, 1.83, f"{1-a.ridge/a.addition:.1%} lower MAE than addition", color=blue, fontsize=13, weight="bold")
    ax.text(.5, 1.48, "The published additive rule was scored on our endpoints.", fontsize=10.3, color=MUTED)
    ax.text(7.12, 1.24, f"{1-b.cdse_ridge/b.additive_model:.1%} lower L2 than addition across the five splits", color=teal, fontsize=12, weight="bold")
    ax.add_patch(Rectangle((.43,.18),13.74,.79, fc="#EDF3F9"))
    ax.text(.6, .68, "B ranks a separate gene-wise adaptation against the nine archived references. The Pearson difference is uncertain.", fontsize=11.2, weight="bold")
    ax.text(.6, .36, "Ahlmann-Eltze et al., Nature Methods (2025), Fig. 1a and Extended Data Fig. 2a. Rank uses mean L2. No change has constant predicted shifts.", fontsize=9.65, color=MUTED)
    return fig
