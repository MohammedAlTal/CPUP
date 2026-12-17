from itertools import combinations

import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from .ensemble_display import PRIMARY_PROGRAMS
from .response_figure_style import FAINT, INK, MUTED


def plot_mask_relationships(edges):
    """Compare all six signed correlations and average absolute RNA gaps across matched masks."""
    pairs = list(combinations(PRIMARY_PROGRAMS, 2))
    keys = ["program_a", "program_b"]
    names = dict(zip(PRIMARY_PROGRAMS, ["G1/S", "MHC-I", "glycolysis", "erythroid output"]))
    measured = edges.groupby(keys).measured_rho.first().loc[pairs].to_numpy()
    random = sorted(set(edges["mask"]) - {"markers", "unmasked"})
    columns, gaps = [measured], []
    for model in ("pca", "scgpt"):
        scores = edges.loc[edges.model.eq(model)].pivot(index=keys, columns="mask", values="predicted_rho")
        scores = scores.loc[pairs, ["unmasked", "markers", *random]].to_numpy()
        residuals = np.abs(scores - measured[:, None]).mean(axis=0)
        columns.extend([scores[:, 0], scores[:, 1], scores[:, 2:].mean(axis=1)])
        gaps.extend([residuals[0], residuals[1], residuals[2:].mean()])
    fig = Figure(figsize=(13.3, 7.4), facecolor="white")
    fig.text(.036, .922, "Which RNA relationships survive marker removal?", size=19.5, color=INK, weight="bold")
    fig.text(.037, .864, f"Norman K562   /   {edges.n_targets.iloc[0]} held-out targets   /   "
             "Spearman ρ between program shifts across single-gene activations", size=10.8, color=MUTED)
    fig.add_artist(Line2D([.036, .964], [.824] * 2, color=FAINT, lw=1))
    cmap = LinearSegmentedColormap.from_list(
        "co_response", ["#97301C", "#F59761", "#F5F7F9", "#3ABEB0", "#00514E"])
    legend = fig.add_axes([.792, .921, .17, .018])
    legend.imshow(np.linspace(0, 1, 256)[None, :], extent=(-1, 1, 0, 1), cmap=cmap, aspect="auto")
    legend.set_xticks([-1, 0, 1], ["−1", "0", "+1"])
    legend.set_yticks([])
    legend.spines[:].set_visible(False)
    legend.tick_params(length=0, pad=3, labelsize=9.1, colors=MUTED)

    centers = [.286, .401, .501, .601, .716, .816, .916]
    for x, label in zip([.286, .501, .816], ["RNA", "PCA", "scGPT"]):
        fig.text(x, .765, label, color=INK, size=12, ha="center", weight="bold")
    fig.text(.036, .709, "Program pair", color=INK, size=10.8, weight="bold")
    headers = [("Unmasked", "#2763B2"), ("No markers", "#B43A32"), ("Random", "#7145AB")]
    for x, (label, color) in zip(centers, [("Measured", MUTED), *headers, *headers]):
        fig.text(x, .709, label, ha="center", size=9.9, weight="bold", color=color)
    for i, (a, b) in enumerate(pairs):
        mid = .646 - .071 * i
        first = "Glycolysis" if names[a] == "glycolysis" else names[a]
        fig.text(.036, mid, f"{first} and {names[b]}", va="center", size=10.6, color=INK)
        if i:
            fig.add_artist(Line2D([.036, .222], [mid + .0355] * 2, lw=.65, color=FAINT))
        for x, vector in zip(centers, columns):
            rho = vector[i]
            fig.add_artist(Rectangle((x - .0485, mid - .033), .097, .066, transform=fig.transFigure,
                                     facecolor=cmap((1 + rho) / 2), edgecolor="none"))
            fig.text(x, mid, f"{rho:+.3f}".replace("-", "−"), ha="center", va="center",
                     color="white" if abs(rho) > .735 else INK, weight="bold", size=11.4)
    fig.add_artist(Line2D([.036, .964], [.232] * 2, color=FAINT, lw=1))
    fig.text(.036, .188, "Mean absolute gap from RNA", size=10.6, weight="bold", color=INK, va="center")
    for x, value in zip(centers[1:], gaps):
        fig.text(x, .188, f"{value:.3f}", ha="center", va="center", color=INK, size=11.5, weight="bold")
    fig.add_artist(Line2D([.036, .964], [.147] * 2, color=FAINT, lw=1))
    fig.text(.036, .091, "The marker mask hides all 21 genes used to score the programs. "
             f"Random columns average {len(random)} matched masks, each hiding 21 other genes.", color=INK, size=9.9)
    fig.text(.036, .044, "RNA scores stay fixed. The gap averages absolute differences across six pairs "
             "within each mask, then across masks. Smaller gaps mean closer agreement.", size=9.4, color=MUTED)
    return fig
