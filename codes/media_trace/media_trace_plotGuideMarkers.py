"""Plot guide-order checks and signed marker contributions for the four stable Wessels responses."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd


def plot_guide_markers(summary, drivers, output_dir):
    """Compare the weakest cutoff ratios and the three pooled-ranked marker contributions per response."""
    cases = [
        ("MED16+MED24", "ribosome_biogenesis_nucleolar", "Ribosome biogenesis"),
        ("MED22+MED24", "ribosome_biogenesis_nucleolar", "Ribosome biogenesis"),
        ("MED22+MED24", "spliceosome_core", "Spliceosome"),
        ("MED22+MED24", "lysosome_vatpase_tfeb", "Lysosome"),
    ]
    tests = pd.read_csv(summary).query("guide_order in [1, 2]")
    ratios = tests.pivot(index=["pair_id", "program_id"], columns=["guide_order", "parent_half"],
                         values="weakest_aligned_ratio")
    ratios = ratios.reindex(index=pd.MultiIndex.from_tuples([c[:2] for c in cases]),
                            columns=pd.MultiIndex.from_product([[1, 2], ["A", "B"]]))
    contributions = pd.read_csv(drivers).query("marker_rank <= 3").set_index(["pair_id", "program_id"])
    names = [f"order{o}_ref{h}_contribution" for o in (1, 2) for h in ("A", "B")]
    if (not np.isfinite(ratios.to_numpy()).all() or not np.isfinite(contributions[names].to_numpy()).all()
            or len(contributions) != 12 or not contributions.groupby(level=[0, 1]).size().eq(3).all()
            or set(contributions.index) != set(ratios.index)):
        raise ValueError("Expected both orders and reference halves, with three markers for each of four responses.")
    output_dir.mkdir(parents=True, exist_ok=True)
    ink, secondary = "#22343D", "#4C5B63"
    colors = ["#086F83", "#B4542A"]
    case_y = np.array([9.35, 6.25, 3.25, .25])
    style = {"font.family": "DejaVu Sans", "font.size": 9, "text.color": ink,
             "axes.labelcolor": ink, "xtick.color": secondary, "svg.fonttype": "none",
             "svg.hashsalt": "wessels-mediator-marker-drivers"}
    with plt.rc_context(style):
        fig, (label, grid, gene, marker) = plt.subplots(
            1, 4, figsize=(9.2, 4.45), gridspec_kw={"width_ratios": [1.33, 1.74, .64, 2.18]})
        fig.subplots_adjust(left=.035, right=.975, top=.786, bottom=.133, wspace=.055)
        for ax in (label, grid, gene, marker):
            ax.set_ylim(-1.13, 10.8)
        for ax in (label, grid, gene):
            ax.axis("off")
        label.set_xlim(0, 1)
        gene.set_xlim(0, 1)
        grid.set_xlim(-.6, 3.6)
        label.text(0, 1.205, "A   Guide-order cutoff ratios", transform=label.transAxes, fontsize=11, weight="semibold")
        gene.text(0, 1.205, "B   Marker contributions", transform=gene.transAxes, fontsize=11, weight="semibold")
        x_axis = grid.get_xaxis_transform()
        xs = [0, .88, 2.13, 3.01]
        order_names = ["MED24 second", "MED24 first"]
        for i, (title, color) in enumerate(zip(order_names, colors)):
            x0, x1 = xs[2*i:2*i+2]
            grid.text((x0+x1)/2, 1.095, title, ha="center", transform=x_axis, fontsize=9.2, color=color)
            grid.plot([x0-.36, x1+.36], [1.064, 1.064], transform=x_axis, lw=1, color=color, clip_on=False)
            for x, half in zip((x0, x1), ("A", "B")):
                grid.text(x, 1.003, half, ha="center", fontsize=8.1, transform=x_axis, color=secondary)
        for axis in (label, grid, gene, marker):
            for separator in (7.77, 4.75, 1.75):
                axis.axhline(separator, color="#DCE2E3", lw=.65, zorder=0)
        for row, (pair, program, title) in enumerate(cases):
            y = case_y[row]
            if row == 0 or pair != cases[row-1][0]:
                label.text(0, y+.83, pair.replace("+", " + "), fontsize=9, weight="semibold", va="center")
            label.text(.045, y, title, fontsize=9, va="center")
            for x, val in zip(xs, ratios.loc[(pair, program)]):
                passed = val > 1
                grid.add_patch(Rectangle((x-.43, y-.53), .86, 1.06, linewidth=0,
                                         facecolor="#F0F3F3" if passed else "#E8CFB4"))
                grid.text(x, y, f"{val:.2f}", ha="center", va="center", fontsize=9.5,
                          weight="normal" if passed else "bold")
            top = contributions.loc[[(pair, program)]].sort_values("marker_rank")
            for dy, (_, hit) in zip([.74, 0, -.74], top.iterrows()):
                gene.text(.95, y+dy, hit.wessels_symbol, ha="right", va="center", fontsize=8.3)
                for order, off in ((1, .115), (2, -.115)):
                    a, b = [hit[f"order{order}_ref{h}_contribution"] for h in ("A", "B")]
                    color = colors[order-1]
                    marker.plot([a, b], [y+dy+off]*2, color=color, lw=1.8, solid_capstyle="round")
                    marker.scatter([a, b], [y+dy+off]*2, color=color, s=10, linewidths=0, zorder=3)
        values = contributions[names].to_numpy().ravel()
        lower, upper = min(0, values.min()), max(0, values.max())
        pad = .055 * (upper-lower)
        marker.set_xlim(lower-pad, upper+pad)
        marker.xaxis.set_major_locator(MaxNLocator(nbins=5))
        marker.grid(axis="x", lw=.5, color="#E8EBEC")
        marker.axvline(0, lw=.9, color="#73838A", zorder=1)
        marker.set_yticks([])
        marker.spines[["top", "right", "left"]].set_visible(False)
        marker.spines["bottom"].set_color("#A1ACAF")
        marker.tick_params(axis="x", labelsize=8, length=3, color="#98A4A7")
        marker.set_xlabel("Weighted log₂ RNA departure", fontsize=9, labelpad=6)
        marker.legend([Line2D([0], [0], color=c, lw=2, marker="o", ms=3) for c in colors],
                      order_names, ncols=2, loc="lower center",
                      bbox_to_anchor=(.5, 1.025), frameon=False, fontsize=8.3, handlelength=1.3,
                      columnspacing=1.25)
        fig.savefig(output_dir / "guide-order-markers.png", dpi=220)
        fig.savefig(output_dir / "guide-order-markers.svg", metadata={"Date": None})
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", type=Path, default=Path("results/mediator_followup/order-summary.csv"))
    parser.add_argument("--drivers", type=Path, default=Path("results/mediator_followup/marker-drivers.csv"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/mediator_followup/figures"))
    args = parser.parse_args()
    plot_guide_markers(args.summary, args.drivers, args.output_dir)
