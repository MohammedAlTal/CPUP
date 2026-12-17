import numpy as np
import pandas as pd
from matplotlib.figure import Figure

from .ensemble_display import PRIMARY_PROGRAMS
from .response_figure_style import FAINT, INK, MUTED, PANEL_LABELS


def plot_scgpt_readout(metrics: pd.DataFrame) -> Figure:
    """Show directly labeled out-of-fold ranking and error alongside the measured RNA references."""
    navy = "#194f70"
    figure = Figure(figsize=(13.1, 6.9))
    figure.text(.045, .919, "How well can each readout recover RNA program shifts?",
                size=20.5, weight="bold", color=navy)
    n = metrics["n_targets"].iloc[0]
    figure.text(.045, .86, f"{n} held-out single-gene targets   ·   Each readout predicts four UCell scores per cell",
                size=12, color=MUTED)
    panels = list(PRIMARY_PROGRAMS)
    pca = metrics.loc[metrics["model"].eq("pca")].set_index("panel_id").loc[panels]
    scgpt = metrics.loc[metrics["model"].eq("scgpt")].set_index("panel_id").loc[panels]
    summaries = [
        (.195, "Across-target rank agreement", "Spearman correlation",
         (("PCA", pca["shift_spearman"]), ("scGPT", scgpt["shift_spearman"]),
          ("RNA halves", pca["split_half_spearman"]))),
        (.604, "Magnitude of target shift error", "Mean absolute error (UCell units)",
         (("PCA", pca["shift_mae"]), ("scGPT", scgpt["shift_mae"]), ("Zero shift", pca["zero_shift_mae"]))),
    ]
    y = np.arange(len(panels))
    for i, (left, title, xlabel, series) in enumerate(summaries):
        axis = figure.add_axes((left, .22, .34, .43))
        figure.text(left, .765, title, weight="bold", size=14, color=INK)
        for j, (name, values) in enumerate(series):
            bars = axis.barh(y + (j - 1) * .225, values, height=.19, label=name,
                             color=("#14766f", "#275e8c", "#9a9fa3")[j])
            for bar, value in zip(bars, values):
                label = f"{value:.2f}" if i == 0 else f"{value:.3f}"
                anchor = value if np.isfinite(value) else 0.
                axis.annotate(label if np.isfinite(value) else "undefined",
                              (anchor, bar.get_y() + bar.get_height() / 2),
                              xytext=(3 if anchor >= 0 else -3, 0), textcoords="offset points",
                              ha="left" if anchor >= 0 else "right", va="center", color=INK, size=8.8)
        axis.set_ylim(len(panels) - .5, -.5)
        axis.set_yticks(y, [PANEL_LABELS[p] for p in panels] if i == 0 else [], size=11)
        axis.tick_params(axis="y", length=0, pad=8)
        axis.set_xlabel(xlabel)
        axis.axvline(0., color="#73848b", linewidth=.7)
        axis.spines[["left", "right", "top"]].set_visible(False)
        axis.grid(axis="x", color=FAINT, linewidth=.7)
        axis.set_axisbelow(True)
        if i == 0:
            axis.set_xlim(-1.25, 1.25)
            axis.set_xticks([-1, -.5, 0, .5, 1])
        else:
            axis.set_xlim(0, max(.001, *(v.max() for _, v in series)) * 1.37)
        axis.legend(loc="lower left", bbox_to_anchor=(0, 1.04), ncol=3, frameon=False, borderaxespad=0,
                    handlelength=1., handletextpad=.45, columnspacing=.85, fontsize=9.5)
    figure.text(.045, .062, "RNA halves rank targets using disjoint cells and controls. The zero-shift baseline "
                "predicts the reference-control level for every target.", size=10.3, color=MUTED)
    return figure
