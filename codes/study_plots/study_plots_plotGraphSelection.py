import numpy as np
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from .ensemble_display import PRIMARY_PROGRAMS
from .graph_fold_paths import CANDIDATES
from .plot_graph_network import NODES
from .response_figure_style import FAINT, INK, MUTED


def plot_graph_selection(neighbors, predictions):
    """Compare training-only neighbor choices and resampling support with held-out errors by fixed neighbor."""
    outer = neighbors.loc[neighbors.inner_fold.eq(0) & neighbors.holdout.str.startswith("fold_")]
    selected = outer.loc[outer.selected].set_index(["panel_id", "holdout"], verify_integrity=True)
    fig = Figure(figsize=(15, 8.2), facecolor="white")
    fig.text(.034, .924, "Does the strongest association pick the most useful predictor?",
             fontsize=20.8, color=INK, weight="bold")
    fig.text(.035, .862, "Norman K562   /   104 pairs   /   Each forecast uses its own program plus one neighbor",
             size=11.8, color=MUTED)
    fig.add_artist(Line2D([.034, .967], [.812, .812], lw=1.25, color=FAINT))
    fig.text(.187, .738, "Neighbor selected in training", weight="bold", size=14, color=INK)
    fig.text(.187, .696, "Share of 300 cell resamples choosing that same neighbor", size=10, color=MUTED)
    fig.text(.628, .738, "Error with one fixed neighbor", weight="bold", size=14, color=INK)
    fig.text(.628, .696, "Held-out MAE by predictor program   /   lower is better", size=10, color=MUTED)
    fig.text(.035, .625, "Forecast for", size=11, color=MUTED, weight="bold")
    for fold in range(5):
        fig.text(.223 + fold * .0805, .625, f"Fold {fold+1}", size=10, color=MUTED, weight="bold", ha="center")
    for k, p in enumerate(PRIMARY_PROGRAMS):
        fig.text(.668 + k * .084, .625, NODES[p][2], size=10.5, weight="bold", color=NODES[p][-1], ha="center")
    for j, p in enumerate(PRIMARY_PROGRAMS):
        y = .549 - j * .103
        fig.text(.035, y, NODES[p][3], va="center", size=11.2, color=NODES[p][-1], weight="bold")
        for fold in range(5):
            row = selected.loc[(p, f"fold_{fold+1}")]
            short, _, fill, ink = NODES[row.neighbor][2:]
            x = .223 + fold * .0805
            fig.add_artist(Rectangle((x-.0385, y-.0475), .077, .095, transform=fig.transFigure, fc=fill, ec="none"))
            fig.text(x, y+.017, short, weight="bold", size=10.9, color=ink, ha="center", va="center")
            fig.text(x, y-.019, f"{row.vote_share:.1%}", size=10.3, color=INK, ha="center", va="center")
        block = predictions.loc[predictions.panel_id.eq(p)]
        loss = block[list(CANDIDATES)].sub(block.observed_shift, axis=0).abs().div(block.scale, axis=0).mean()
        others = [q for q in PRIMARY_PROGRAMS if q != p]
        for k, q in enumerate(PRIMARY_PROGRAMS):
            x = .668 + k * .084
            if p == q:
                fig.text(x, y, "—", size=13, color=MUTED, ha="center", va="center")
                continue
            error = loss.iloc[others.index(q)]
            best = np.isclose(error, loss.min(), atol=1e-12, rtol=0)
            fig.add_artist(Rectangle((x-.04, y-.047), .080, .094, transform=fig.transFigure,
                                     fc="#D4F3EB" if best else "#F0F4F8", ec="#047960" if best else "none",
                                     lw=1.6))
            fig.text(x, y, f"{error:.4f}", size=11.4, color="#005744" if best else INK, ha="center",
                     va="center", weight="bold" if best else "normal")
    fig.add_artist(Line2D([.604, .604], [.186, .765], color=FAINT, lw=1))
    fig.add_artist(Line2D([.034, .967], [.155, .155], color=FAINT, lw=1))
    fig.text(.035, .098, "Each fold selects the strongest absolute correlation among training doubles. "
             "GLY denotes glycolytic enzymes and ERY denotes erythroid output.", size=10.3, color=INK)
    fig.text(.035, .048, "Green outlines mark the lowest error in each row after evaluation. "
             "The same fixed neighbor is used in all five folds for each column on the right.", size=10.3, color=MUTED)
    return fig
