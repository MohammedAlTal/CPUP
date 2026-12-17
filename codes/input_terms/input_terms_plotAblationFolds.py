"""Draw overall out-of-fold error and the incremental feature gain in each fold."""

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Normalize
from matplotlib.ticker import MaxNLocator

from .figure_style import DIVERGING, EXTRA_TERMS, FIGURE_STYLE, GRID, INK, MODEL_LABELS


def plot_ablation_folds(predictions, directory):
    """Average held-out absolute errors over the primary endpoints and show each fold's differences."""
    primary = predictions.loc[predictions.role.eq("primary")]
    errors = primary.groupby("model").abs_error.mean().reindex(MODEL_LABELS)
    fold_errors = primary.pivot_table(index="model", columns="development_fold", values="abs_error")
    fold_gains = fold_errors.loc[list(EXTRA_TERMS)].rsub(fold_errors.loc["sum"], axis="columns")
    limit = max(0.001, np.abs(fold_gains.to_numpy()).max())
    norm = Normalize(-limit, limit)
    with mpl.rc_context(FIGURE_STYLE):
        fig, (left, right) = plt.subplots(1, 2, figsize=(8.9, 3.0),
                                          gridspec_kw={"width_ratios": [1.04, 1.18]})
        fig.subplots_adjust(left=.166, right=.985, bottom=.22, top=.86, wspace=.48)
        left.set_title("A   Overall error", loc="left", fontsize=11, weight="semibold", pad=11)
        right.set_title("B   Gain over calibrated sum", loc="left", fontsize=11, weight="semibold", pad=11)
        colors = ["#64737c", "#b67a10", "#70527e", "#70527e", "#70527e"]
        left.barh(range(len(errors)), errors, height=.60, color=colors, zorder=3)
        left.set_yticks(range(len(errors)), MODEL_LABELS.values())
        left.set_ylim(len(errors) - .5, -.5)
        left.set_xlim(0, max(errors) * 1.23)
        left.xaxis.set_major_locator(MaxNLocator(nbins=4, prune="upper"))
        left.grid(axis="x", color=GRID, linewidth=.7, zorder=0)
        left.spines[:].set_visible(False)
        left.tick_params(axis="both", length=0)
        left.tick_params(axis="y", pad=7)
        for row, value in enumerate(errors):
            left.text(value + max(errors) * .018, row, f"{value:.4f}", va="center", fontsize=10)
        left.set_xlabel("Mean absolute error", fontsize=10.5, labelpad=7)

        right.imshow(fold_gains, cmap=DIVERGING, norm=norm, aspect="auto")
        right.set_xticks(range(len(fold_gains.columns)), fold_gains.columns, fontsize=10)
        right.set_yticks(range(len(fold_gains.index)), EXTRA_TERMS.values(), fontsize=10.8)
        right.set_xlabel("Held-out fold", fontsize=10, labelpad=6)
        right.tick_params(length=0, pad=6)
        right.set_xticks(np.arange(-.5, len(fold_gains.columns)), minor=True)
        right.set_yticks(np.arange(-.5, len(fold_gains.index)), minor=True)
        right.tick_params(which="minor", length=0)
        right.grid(which="minor", color="white", linewidth=2)
        right.spines[:].set_visible(False)
        for (row, col), value in np.ndenumerate(fold_gains.to_numpy()):
            color = "white" if abs(value) > .74 * limit else INK
            label = "≈0" if abs(value) < .00005 else f"{value:+.4f}".replace("-", "−")
            right.text(col, row, label, color=color, ha="center", va="center",
                       fontsize=8.7)
        directory.mkdir(parents=True, exist_ok=True)
        fig.savefig(directory / "feature-error-by-fold.png", dpi=190)
        fig.savefig(directory / "feature-error-by-fold.svg", metadata={"Date": None})
        plt.close(fig)
