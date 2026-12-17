from itertools import combinations

import numpy as np
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch

from .ensemble_display import PRIMARY_PROGRAMS
from .plot_graph_network import LINE_BASE, LINE_SCALE, NEGATIVE, NODES, POSITIVE, plot_graph_network
from .response_figure_style import FAINT, INK, MUTED


def plot_graph_networks(relationships, masking=False):
    """Compare measured co-response with four paired estimates on a common set of interventions."""
    pairs = list(combinations(PRIMARY_PROGRAMS, 2))
    if masking:
        data = relationships.loc[relationships["mask"].isin(["unmasked", "markers"])].copy()
        data = data.rename(columns={"measured_rho": "observed_rho"})
        data["model"] = data.model + "_" + data["mask"]
        data["absolute_gap"] = (data.predicted_rho - data.observed_rho).abs()
        labels = {"pca_unmasked": "PCA unmasked", "pca_markers": "PCA masked",
                  "scgpt_unmasked": "scGPT unmasked", "scgpt_markers": "scGPT masked"}
        valid_size = data.n_targets.eq(105).all()
        title_text = "How does hiding the markers change the network?"
        subtitle = "105 held-out targets   /   Spearman ρ between program shifts across single-gene activations"
        footer = ("Masked readouts hide all 21 program markers. RNA scores, target folds and scGPT sampling "
                  "priorities stay fixed across input conditions.")
    else:
        labels = {"own": "Own program", "all": "All programs",
                  "graph": "Graph-guided", "random": "Random neighbor"}
        data = relationships.loc[relationships.model.isin(labels)]
        valid_size = data.n_pairs.eq(104).all()
        title_text = "How well do forecasts recover the RNA network?"
        subtitle = "104 development pairs   /   Spearman ρ between program shifts across double activations"
        footer = ("Graph-guided forecasts use one neighbor selected in training. "
                  "The random panel averages correlations and absolute gaps separately over 81 neighbor maps.")
    table = data.set_index(["model", "program_a", "program_b"], verify_integrity=True)
    if len(table) != 24 or not valid_size or set(data.model) != set(labels):
        raise ValueError("Expected six correlations for each of four models on the frozen cohort.")
    measured = table.loc[next(iter(labels))].loc[pairs].observed_rho.to_numpy()
    fields = data[["observed_rho", "predicted_rho", "absolute_gap"]].to_numpy()
    if not np.isfinite(fields).all() or np.any(np.abs(fields[:, :2]) > 1):
        raise ValueError("Undefined or invalid program correlation.")
    fig = Figure(figsize=(15.4, 9.85), facecolor="white")
    fig.text(.035, .937, title_text, size=21, weight="bold", color=INK)
    fig.text(.036, .89, "Norman K562   /   " + subtitle, size=11.5, color=MUTED)
    for x, label, color in [(.753, "Positive", POSITIVE), (.863, "Negative", NEGATIVE)]:
        fig.add_artist(Line2D([x, x + .025], [.946] * 2, color=color, lw=4, solid_capstyle="round"))
        fig.text(x + .034, .946, label, color=color, weight="bold", size=10.8, va="center")
    fig.add_artist(Line2D([.034, .966], [.858] * 2, lw=1, color=FAINT))
    for x in (.3425, .6575):
        fig.add_artist(Line2D([x] * 2, [.129, .837], lw=.8, color=FAINT))
    fig.add_artist(Line2D([.038, .962], [.485] * 2, lw=.8, color=FAINT))
    panels = [("measured", "Measured RNA", 0, 0)]
    panels.extend((k, v, i % 2 + 1, i // 2) for i, (k, v) in enumerate(labels.items()))
    for model, title, col, row in panels:
        x, y = .035 + col * .315, .508 - row * .377
        bg = "#F0F6FB" if model == "measured" else "white"
        if model == "measured":
            fig.add_artist(FancyBboxPatch((x - .004, y - .011), .302, .347,
                           boxstyle="round,pad=0,rounding_size=.013", transform=fig.transFigure,
                           facecolor=bg, edgecolor="none", zorder=-1))
            correlations = measured
            summary = "Reference"
        else:
            frame = table.loc[model].loc[pairs]
            if not np.allclose(measured, frame.observed_rho, rtol=0, atol=1e-12):
                raise ValueError("Each network must share the same measured correlations.")
            correlations = frame.predicted_rho.to_numpy()
            summary = f"Mean gap  {frame.absolute_gap.mean():.3f}"
        fig.text(x + .009, y + .303, title, color=INK, size=14.3, weight="bold", va="center")
        fig.text(x + .285, y + .303, summary, color=MUTED, size=10.3, ha="right", va="center")
        plot_graph_network(fig.add_axes([x + .005, y, .284, .268]), correlations, bg)

    fig.text(.043, .431, "Reading the networks", color=INK, size=14.3, weight="bold", va="center")
    for i, (_, _, short, label, fill, outline) in enumerate(NODES.values()):
        y = .379 - i * .045
        fig.text(.063, y, short, size=9.2, weight="bold", color=outline, va="center", ha="center",
                 bbox={"boxstyle": "round,pad=.3", "facecolor": fill, "edgecolor": outline, "lw": 1})
        fig.text(.097, y, label, size=10.5, color=INK, va="center")
    for j, value in enumerate((.1, .3, .5)):
        x = .045 + j * .091
        fig.add_artist(Line2D([x, x + .038], [.192] * 2, color=MUTED,
                              lw=LINE_BASE + LINE_SCALE * value, solid_capstyle="round"))
        fig.text(x + .046, .192, f"{value:.1f}", size=10, color=MUTED, va="center")
    fig.text(.043, .145, "Thicker lines show larger |ρ|.", size=10.2, color=MUTED)
    fig.add_artist(Line2D([.034, .966], [.103] * 2, lw=.9, color=FAINT))
    fig.text(.036, .064, "Each line shows co-response across interventions. Mean gap is the average absolute "
             "difference from RNA across all six correlations. Smaller is closer.", size=10.5, color=INK)
    fig.text(.036, .027, footer, size=10, color=MUTED)
    return fig
