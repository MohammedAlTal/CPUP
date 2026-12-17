from pathlib import Path

import pandas as pd
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

from .response_figure_style import INK, MUTED, FAINT


def plot_retrieval_benchmark(root: Path) -> Figure:
    """Compare mean ranking performance with the original recall operating points on the same splits."""
    data = pd.read_csv(root / "results/interaction_retrieval/summary.csv")
    rows = data[data.endpoint.eq("published")].sort_values("average_precision", ascending=False)
    local = {"singles_tail": "Both singles", "unweighted": "Equal weights", "partner": "Partner weighting",
             "matched_support": "Matched support", "sum_tail": "Sum classifier", "product": "Parent product",
             "ridge": "Gene-wise ridge", "sum_ridge": "Sum-only ridge"}
    archive = {"scgpt": "scGPT", "no_change": "No change", "scbert": "scBERT", "uce": "UCE",
               "gears": "GEARS", "scfoundation": "scFoundation", "geneformer": "Geneformer", "cpa": "CPA"}
    if set(rows.method) != local.keys() | archive.keys() or len(rows) != 16:
        raise ValueError("Expected all eight archived methods and eight local entries.")
    teal, violet, orange = "#00786F", "#72569C", "#B64917"
    fig = Figure(figsize=(14.6, 9.0))
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 14.6), ylim=(0, 9))
    ax.set_axis_off()
    ax.text(.45, 8.46, "The best ranking depends on how many errors we allow", size=22, weight="bold")
    ax.text(.47, 8.06, "Norman K562   /   1,000 genes × 62 held-out pairs per split   /   Mean of five overlapping splits   /   Higher is better", size=12, color=MUTED)
    for x, label, col in [(.47, "CDSE model or control", teal), (3.64, "Archived prediction", violet),
                          (6.65, "Proposed model", orange)]:
        ax.add_patch(Rectangle((x, 7.61), .17, .17, fc=col, lw=0))
        ax.text(x+.26, 7.695, label, va="center", size=11.3, color=col, weight="bold")
    ax.text(14.1, 7.69, "Bold numbers lead each column", ha="right", va="center", size=11, color=MUTED)
    ax.text(.47, 7.12, "Method", size=12.6, weight="bold")
    ax.text(3.44, 7.12, "Average precision", size=12.6, weight="bold")
    ax.text(8.24, 7.12, "Within pair", ha="center", size=12.4, weight="bold")
    ax.text(9.99, 7.12, "Top 100", ha="center", size=12.4, weight="bold")
    ax.text(12.49, 7.12, "Published recall curve", ha="center", size=12.4, weight="bold")
    for x, label, align in [(.47, "Sorted by average precision", "left"), (3.44, "All gene–pair scores", "left"),
                            (8.24, "Mean AP", "center"), (9.99, "True hits", "center"),
                            (11.66, "10% FDP", "center"), (13.34, "20% FDP", "center")]:
        ax.text(x, 6.84, label, size=10.7, ha=align, color=MUTED)
    for i, r in enumerate(rows.itertuples()):
        y = 6.49-i*.338
        color = orange if r.method == "partner" else teal if r.method in local else violet
        if i%2 == 0 or r.method=="partner":
            ax.add_patch(Rectangle((.37, y-.169), 13.84, .338, fc="#FDF0E5" if r.method=="partner" else "#F3F7F9", lw=0))
        ax.add_patch(Rectangle((.47, y-.10), .055, .20, fc=color, lw=0))
        ax.text(.65, y, (local | archive)[r.method], color=color, va="center", size=11.5, weight="bold")
        ax.add_patch(Rectangle((3.44, y-.078), 2.86*r.average_precision/.40, .156, fc=color, lw=0))
        for x, metric, fmt in [(6.98,"average_precision",".4f"),(8.24,"within_pair_ap",".4f"),
                               (9.99,"hits100",".1f"),(11.66,"recall10",".2%"),(13.34,"recall20",".2%")]:
            value = getattr(r, metric)
            ax.text(x, y, format(value, fmt), size=11.3, color=INK, va="center", ha="center",
                    weight="bold" if value == rows[metric].max() else "normal")
    for y in (6.68, 1.23):
        ax.plot([.37, 14.21], [y,y], lw=1, color=FAINT)
    ax.text(.47, .92, "AP summarizes precision across the ranking. Within-pair AP averages over pairs with a positive label. Top 100 counts hits per split.", size=10.8)
    ax.text(.47, .59, "FDP is the fraction of selected calls that are false. Recall uses the paper’s interpolated curve. These points do not guarantee prospective error control.", size=10.5, color=MUTED)
    ax.text(.47, .26, "Ahlmann-Eltze et al., Nature Methods (2025), Fig. 1c. CDSE computed AP and top-100 counts from the archived and local predictions.", size=10.5, color=MUTED)
    return fig
