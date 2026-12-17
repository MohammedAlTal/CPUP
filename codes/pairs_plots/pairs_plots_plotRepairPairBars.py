"""Mirror the two repair-program variance rankings across a single list of Norman pairs."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .plot_repair_pairs import PROGRAMS


def plot_repair_pair_bars(influence_path, output_dir):
    """Place the top five pairs in either program on shared ranks, with signed margins in the outer columns."""
    data = pd.read_csv(influence_path, dtype={"budget": str})
    rows = data.loc[data.assay.eq("original") & data.budget.eq("full") & data.panel_id.isin(PROGRAMS)]
    shares = rows.pivot(index="pair_id", columns="panel_id", values="variance_share_pct")[list(PROGRAMS)]
    margins = rows.pivot(index="pair_id", columns="panel_id", values="fold_centered_margin")[list(PROGRAMS)]
    if len(shares) != 104 or not np.isfinite(shares).all().all() or not np.isfinite(margins).all().all():
        raise ValueError("Expected two finite program estimates for all 104 held-out pairs.")
    np.testing.assert_allclose(shares.sum(axis=0), 100, rtol=1e-7)
    ranks = shares.rank(ascending=False, method="min").min(axis=1)
    order = pd.DataFrame({"rank": ranks, "maximum": shares.max(axis=1)}).query("rank <= 5")
    order = order.reset_index().sort_values(["rank", "maximum", "pair_id"], ascending=[True, False, True]).pair_id
    y = np.arange(len(order))
    tip_room = max(3.2, shares.to_numpy().max() * .16)
    limit = shares.to_numpy().max() + tip_room
    colors = ("#A94637", "#385973")
    style = {"font.family": "DejaVu Sans", "font.size": 10, "text.color": "#2E2A29",
             "svg.fonttype": "none", "svg.hashsalt": "cdse-repair-pair-bars"}
    with plt.rc_context(style):
        fig = plt.figure(figsize=(9.65, 1.9 + .39 * len(order)))
        fig.suptitle("Norman repair-pair uncertainty", x=.04, y=.964, ha="left", fontsize=17, weight="semibold")
        grid = fig.add_gridspec(1, 5, left=.035, right=.965, top=.77, bottom=.14, wspace=.05,
                                width_ratios=[.95, 3.1, 2.1, 3.1, .95])
        left_margin, left, names, right, right_margin = [fig.add_subplot(grid[0, i]) for i in range(5)]
        for axis in fig.axes:
            axis.set_ylim(len(y)-.45, -.55)
            axis.set_yticks([])
            axis.spines[:].set_visible(False)
        names.axis("off")
        for row, gene_pair in enumerate(order):
            names.text(.5, row, gene_pair.replace("+", " + "), ha="center", va="center", fontsize=10)
        for index, (panel, ax, outer, color) in enumerate(zip(PROGRAMS, (left, right), (left_margin, right_margin), colors)):
            values = shares.loc[order, panel].to_numpy()
            ax.set_axisbelow(True)
            ax.grid(axis="x", color="#E9E5E0", linewidth=.7)
            ax.barh(y, values, height=.48, color=color)
            ax.set_title(PROGRAMS[panel], loc="center", fontsize=12, color=color, weight="semibold", pad=11)
            ax.set_xlim((limit, 0) if index == 0 else (0, limit))
            ticks = np.arange(0, limit, 5)
            ax.set_xticks(ticks, [f"{v:g}" for v in ticks])
            ax.tick_params(axis="x", colors="#655D58", length=0, pad=6, labelsize=8)
            for row, value in enumerate(values):
                ax.text(value + .3, row, f"{value:.1f}%", va="center", ha="right" if index == 0 else "left",
                        fontsize=9.2, color=color)
            outer.axis("off")
            outer.text(.5, 1.025, "Margin −\nfold mean", transform=outer.transAxes, va="bottom", ha="center",
                       fontsize=9, color="#615951")
            for row, value in enumerate(margins.loc[order, panel]):
                outer.text(.5, row, f"{value:+.3f}".replace("-", "−"), va="center", ha="center", fontsize=9.1)
        fig.text(.5, .042, "Share of program variance (%)", ha="center", fontsize=10)
        out = Path(output_dir)
        out.mkdir(parents=True, exist_ok=True)
        for ext in ("png", "svg"):
            fig.savefig(out / f"norman-repair-pair-bars.{ext}", dpi=300, facecolor="white",
                        metadata={"Date": None} if ext == "svg" else None)
        plt.close(fig)


if __name__ == "__main__":
    base = Path("results/repair_pair_influence")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--influence", type=Path, default=base / "pair-influence.csv")
    cli.add_argument("--output-dir", type=Path, default=base / "figures")
    args = cli.parse_args()
    plot_repair_pair_bars(args.influence, args.output_dir)
