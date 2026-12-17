from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, FuncFormatter
import numpy as np


def plot_selection(overall, pairs, output_dir):
    """Show the mean error for each gene pool beside the paired error differences."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    result = overall.set_index("weighting", verify_integrity=True).loc["pair"]
    differences = pairs.variance_minus_center.to_numpy()
    variance, centers = "#AF542F", "#176A70"
    ink, muted, rule = "#222D2E", "#546166", "#DBE0DD"
    style = {"font.family": "DejaVu Sans", "font.size": 9, "text.color": ink,
             "axes.labelcolor": ink, "xtick.color": muted, "ytick.color": muted, "pdf.fonttype": 42}
    with plt.rc_context(style):
        fig = plt.figure(figsize=(8.6, 3.95), facecolor="white")
        fig.text(.065, .915, "Does variance alone select predictive genes?", fontsize=16, weight="semibold")
        fig.text(.066, .84, f"Norman  /  {int(result.n_targets)} held targets  /  {len(pairs)} development pairs",
                 color=muted, fontsize=9.5)
        left = fig.add_axes([.067, .235, .298, .41])
        right = fig.add_axes([.485, .235, .475, .41])
        left.set_title("Mean prediction error", loc="left", pad=16, weight="semibold", fontsize=11)
        right.set_title("Error difference by pair", loc="left", pad=16, weight="semibold", fontsize=11)
        values = [result.variance_mae, result.center_mae]
        limit = max(values) * 1.23
        left.set_xlim(0, limit)
        left.set_ylim(-.56, 1.68)
        for y, value, color, label in zip((1, 0), values, (variance, centers), ("Variance only", "Cluster centers")):
            left.barh(y, value, height=.27, color=color, linewidth=0, zorder=3)
            left.text(0, y + .255, label, va="bottom", weight="medium", fontsize=9.3)
            left.text(value + .02 * limit, y, f"{value:.3f}", va="center", color=color,
                      weight="semibold", fontsize=9.5)
        left.set_yticks([])
        left.xaxis.set_major_locator(MaxNLocator(nbins=4, steps=[1, 2, 5, 10]))
        left.grid(axis="x", color=rule, lw=.65)
        left.set_xlabel("Scaled MAE  (lower is better)", labelpad=7)
        extent = max(np.max(np.abs(differences)), 1e-6)
        ticks = MaxNLocator(nbins=9).tick_values(0, extent)
        width = ticks[1] - ticks[0]
        # Anchor one bin boundary at zero so both signs have a consistent color.
        lower = min(-1, int(np.floor(differences.min() / width)))
        upper = max(1, int(np.ceil(differences.max() / width)))
        edges = width * np.arange(lower, upper + 1)
        counts, _ = np.histogram(differences, edges)
        right.bar(edges[:-1], counts, align="edge", width=width, color=np.where(edges[:-1] < 0, variance, centers),
                  edgecolor="white", linewidth=.8, zorder=3)
        right.axvline(0, color=ink, lw=1)
        right.set_xlim(edges[0] - .08 * width, edges[-1] + .08 * width)
        right.yaxis.set_major_locator(MaxNLocator(integer=True, nbins=4))
        right.xaxis.set_major_locator(MaxNLocator(nbins=6, steps=[1, 2, 2.5, 5, 10]))
        right.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:+.2f}".replace("-", "−") if abs(x)>1e-12 else "0"))
        right.set_ylabel("Pairs", labelpad=5)
        right.grid(axis="y", color=rule, lw=.65)
        right.set_xlabel("Scaled MAE  (variance − centers)", labelpad=7)
        right.text(0, -.39, f"← Variance lower ({sum(differences < 0)})", transform=right.transAxes,
                   color=variance, fontsize=8.8)
        right.text(1, -.39, f"Centers lower ({sum(differences > 0)}) →", transform=right.transAxes,
                   color=centers, ha="right", fontsize=8.8)
        estimate = (f"Δ {result.variance_minus_center:+.4f}   (95% CI "
                    f"{result.pair_bootstrap_low:+.4f} to {result.pair_bootstrap_high:+.4f})").replace("-", "−")
        left.text(0, -.39, estimate, transform=left.transAxes, fontsize=8.2, color=muted)
        for ax in [left, right]:
            ax.spines[:].set_visible(False)
            ax.spines["bottom"].set_visible(True)
            ax.spines["bottom"].set_color("#AAB4B1")
            ax.tick_params(length=0, labelsize=8.5)
            ax.set_axisbelow(True)
        for extension in ["png", "pdf"]:
            metadata = {"CreationDate": None, "ModDate": None} if extension == "pdf" else None
            fig.savefig(output_dir / f"norman-variance-selection.{extension}", dpi=260, metadata=metadata)
        plt.close(fig)
