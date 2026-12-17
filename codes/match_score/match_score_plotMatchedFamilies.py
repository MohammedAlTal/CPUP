"""Show the biological forecasts relative to equally sized, expression-matched random panels."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator, StrMethodFormatter
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde


LABELS = {"A_manual": "Manual", "B_hallmark": "Hallmark", "C_collectri": "CollecTRI",
          "D_nmf": "Control NMF", "E_coresponse": "Co-response"}


def plot_matched_families(draw_path, comparison_path, output_dir):
    """Place each biological result inside the corresponding matched random error distribution."""
    draws = pd.read_csv(draw_path)
    table = pd.read_csv(comparison_path).set_index(["dataset", "family", "model"])
    means = table.matched_mean_mae
    lo = min((100 * (1 - table.matched_q975 / means)).min(), table.advantage_pct.min())
    hi = max((100 * (1 - table.matched_q025 / means)).max(), table.advantage_pct.max())
    pad = (hi - lo) * .085
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    style = {"font.family": "DejaVu Sans", "svg.fonttype": "none", "svg.hashsalt": "matched-panels-v1",
             "axes.unicode_minus": True, "text.color": "#292923", "font.size": 10}
    with plt.rc_context(style):
        fig, axes = plt.subplots(2, 2, figsize=(8.4, 5.85), sharey=True, sharex=True)
        fig.subplots_adjust(left=.2, bottom=.13, right=.98, top=.785, wspace=.19, hspace=.23)
        actual, fill, outline = "#A53D2D", "#CCD4D7", "#75858D"
        for i, (model, label) in enumerate((("ensemble", "Penalized ensemble"), ("ridge", "Ridge"))):
            for j, (screen, title) in enumerate((("norman", "Norman"), ("wessels", "Wessels"))):
                ax = axes[i, j]
                for y, family in enumerate(LABELS):
                    row = table.loc[(screen, family, model)]
                    subset = draws.loc[(draws.dataset == screen) & (draws.family == family) & (draws.draw > 0)]
                    if len(subset) != row.n_draws:
                        raise ValueError("The draw archive and summary disagree.")
                    random_errors = subset[f"{model}_mae"].to_numpy()
                    gains = 100 * (1 - random_errors / row.matched_mean_mae)
                    x = np.linspace(*np.quantile(gains, [.025, .975]), num=100)
                    density = gaussian_kde(gains)(x)
                    width = .33 * density / density.max()
                    ax.fill_between(x, y-width, y+width, facecolor=fill, edgecolor=outline, linewidth=.7, zorder=2)
                    ax.plot(row.advantage_pct, y, "D", ms=6.9, mfc=actual, mec="white", mew=.75, zorder=4)
                    if row.supported:
                        ax.annotate("*", (row.advantage_pct, y), (5,-2), textcoords="offset points",
                                    color=actual, fontsize=14, weight="bold", va="center")
                if i == 0:
                    ax.set_title(f"{title}  ·  {int(row.n_pairs)} pairs", loc="left", fontsize=12,
                                 fontweight="semibold", pad=9)
                ax.axvline(0, color="#7B8486", linestyle=(0, (2.5, 3)), linewidth=.8, zorder=3)
                ax.set_axisbelow(True)
                ax.grid(axis="x", color="#E8E8E5", linewidth=.65)
                ax.spines[:].set_visible(False)
                ax.set_xlim(lo-pad, hi+pad)
                ax.set_ylim(4.59, -.59)
                ax.set_yticks(range(len(LABELS)), labels=LABELS.values())
                ax.tick_params(axis="both", length=0, pad=5, labelsize=10)
                ax.xaxis.set_major_locator(MaxNLocator(nbins=6, steps=[1, 2, 2.5, 5, 10]))
                ax.xaxis.set_major_formatter(StrMethodFormatter("{x:g}%"))
            box = axes[i, 0].get_position()
            fig.text(.028, (box.y0+box.y1)/2, label, ha="center", va="center", rotation=90,
                     fontsize=10.2, fontweight="semibold", color="#4D5050")
        fig.text(.025, .946, "Biological vs. matched random gene panels", fontsize=17, fontweight="semibold")
        fig.legend(handles=[Line2D([], [], marker="D", ms=6.3, linestyle="none", color=actual, label="Biological"),
                            Patch(facecolor=fill, edgecolor=outline, label="Matched random · middle 95%")],
                   loc="upper left", bbox_to_anchor=(.02, .925), ncol=2, frameon=False, fontsize=9.5,
                   handlelength=1.1, columnspacing=1.5, borderpad=0)
        fig.text(.61, .895, "* Holm-adjusted P ≤ 0.05", fontsize=9.3)
        fig.text(.585, .049, "Error reduction relative to the matched random mean", ha="center", fontsize=11)
        for extension in ("svg", "png"):
            fig.savefig(out / f"matched-random-families.{extension}", dpi=300, facecolor="white",
                        metadata={"Date": None} if extension == "svg" else None)
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--draws", type=Path, default=Path("results/random_family_models/draw-errors.csv"))
    parser.add_argument("--comparison", type=Path, default=Path("results/random_family_review/family-comparison.csv"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/random_family_review/figures"))
    args = parser.parse_args()
    plot_matched_families(args.draws, args.comparison, args.output_dir)
