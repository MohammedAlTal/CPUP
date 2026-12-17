from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np


def plot_screen_selection(comparison, output_dir):
    """Show model errors and the paired difference with a common scale for each row."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    results = comparison.set_index("screen", verify_integrity=True).loc[["Norman", "Wessels"]]
    ink, muted, grid = "#24343A", "#51616A", "#DBE0E2"
    variance, centers = "#AA4E26", "#177378"
    style = {"font.family": "DejaVu Sans", "font.size": 9.2, "text.color": ink, "axes.labelcolor": ink,
             "xtick.color": muted, "ytick.color": muted, "pdf.fonttype": 42}
    largest_mae = results[["variance_mae", "center_mae"]].to_numpy().max()
    extent = np.abs(results[["pair_bootstrap_low", "pair_bootstrap_high"]].to_numpy()).max()
    step = MaxNLocator(nbins=3, steps=[1, 2, 2.5, 5, 10]).tick_values(0, max(extent, .001))[1]
    bound = step * np.ceil(extent / step)
    with plt.rc_context(style):
        fig = plt.figure(figsize=(8.0, 4.1), facecolor="white")
        for i, (screen, result) in enumerate(results.iterrows()):
            x = [.20, .625][i]
            width = .315
            method = ["CRISPR activation", "RNA knockdown"][i]
            fig.text(x, .924, f"{screen}   /   {method}", fontsize=13, weight="semibold")
            fig.text(x, .861, f"{int(result.n_pairs)} pairs  ·  {int(result.n_targets)} held targets",
                     color=muted)
            ax = fig.add_axes([x, .535, width, .244])
            values = [result.variance_mae, result.center_mae]
            ax.barh([1, 0], values, height=.37, color=[variance, centers], zorder=3)
            for y, value in zip([1, 0], values):
                ax.text(value + .024 * largest_mae, y, f"{value:.4f}", va="center", color=ink, fontsize=9.3)
            ax.set_xlim(0, largest_mae * 1.30)
            ax.set_ylim(-.50, 1.5)
            ax.set_yticks([1, 0], ["Variance only", "Cluster centers"] if i == 0 else [])
            ax.xaxis.set_major_locator(MaxNLocator(nbins=4, steps=[1, 2, 2.5, 5, 10]))
            ax.grid(axis="x", color=grid, lw=.65)
            ax.tick_params(axis="y", pad=9, labelcolor=ink)
            ax.set_xlabel("Mean scaled error", labelpad=4)

            delta = fig.add_axes([x, .16, width, .15])
            delta.axvline(0, color="#839096", ls=(0, (3, 2)), lw=1)
            difference = result.variance_minus_center
            low, high = result.pair_bootstrap_low, result.pair_bootstrap_high
            delta.hlines(0, low, high, color=ink, lw=2.5)
            delta.vlines([low, high], -.13, .13, color=ink, lw=1.2)
            delta.plot(difference, 0, marker="D", color=ink, ms=5)
            delta.set_xlim(-1.06 * bound, 1.06 * bound)
            delta.set_ylim(-.42, .42)
            delta.set_xticks([-bound, 0., bound], [f"−{bound:g}", "0", f"+{bound:g}"])
            delta.set_yticks([])
            estimate = f"{difference:+.4f}   [{low:+.4f}, {high:+.4f}]".replace("-", "−")
            delta.set_title(estimate, fontsize=9.4, loc="center", color=ink, pad=4)
            for panel in [ax, delta]:
                panel.spines[:].set_visible(False)
                panel.spines["bottom"].set_visible(True)
                panel.spines["bottom"].set_color("#AEB8BC")
                panel.tick_params(length=0, labelsize=8.5)
                panel.set_axisbelow(True)
        fig.text(.184, .245, "Difference\n[95% interval]", ha="right", va="center", color=ink, fontsize=9.1)
        fig.text(.563, .026, "Scaled error difference   (variance − centers)", ha="center", fontsize=9.2)
        for extension in ["png", "pdf"]:
            metadata = {"CreationDate": None, "ModDate": None} if extension == "pdf" else None
            fig.savefig(output_dir / f"norman-wessels-gene-selection.{extension}", dpi=300, metadata=metadata)
        plt.close(fig)
