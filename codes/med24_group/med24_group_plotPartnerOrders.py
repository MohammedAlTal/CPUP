"""Plot the weakest above-addition evidence across the two physical MED24 guide orders."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator, StrMethodFormatter
import numpy as np
import pandas as pd


def plot_partner_orders(comparison, order_views, reference_comparison, reference_views, output_dir):
    """Show pooled ratios and the limiting measurement for each order and reference half."""
    index_pair = "MED22+MED24"
    partners = pd.read_csv(comparison).set_index("pair_id", verify_integrity=True)
    index = pd.read_csv(reference_comparison).set_index("pair_id").loc[[index_pair]]
    index["partner"] = "MED22"
    pairs = pd.concat([partners, index], verify_integrity=True)
    orders = ["MED24 first", "Partner first"]
    external = pd.read_csv(order_views)
    prior = pd.read_csv(reference_views).query("pair_id == @index_pair").copy()
    prior["order_label"] = np.where(prior.construct.str.startswith("MED24_g1:"), *orders)
    views = pd.concat([external, prior]).set_index(["pair_id", "order_label", "parent_half"],
                                                  verify_integrity=True).sort_index()
    expected = pd.MultiIndex.from_product([pairs.index[pairs.order_eligible], orders, ["A", "B"]])
    if set(views.index) != set(expected) or not np.isfinite(views.min_ratio).all():
        raise ValueError("Both physical guide orders require a scored A and B reference half.")
    measured = partners.loc[partners.order_eligible].sort_values("partner")
    unscored = partners.loc[~partners.order_eligible].sort_values("partner")
    groups = [("Both orders", measured), ("Insufficient cells", unscored), ("Mediator reference", index)]
    rows, headings = {}, {}
    cursor = 0.
    for heading, group in groups:
        if group.empty:
            continue
        headings[heading] = cursor
        cursor += .84
        for pair_id in group.index:
            rows[pair_id] = cursor
            cursor += 1.
        cursor += .32

    ink, muted, rule, tint = "#26333B", "#59666B", "#91A0A2", "#F6EACF"
    marks = [("A", "o", "#175C6D", -.12), ("B", "D", "#9A3F24", .12)]
    style = {"font.family": "DejaVu Sans", "font.size": 9, "text.color": ink,
             "xtick.color": muted, "svg.fonttype": "none", "svg.hashsalt": "wessels-med24-partners"}
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    lo = min(-.17, np.floor(views.min_ratio.min() * 2) / 2 - .06)
    hi = max(1.25, np.ceil(views.min_ratio.max() * 2) / 2 + .06)
    with plt.rc_context(style):
        fig = plt.figure(figsize=(9.05, 1.34 + .252 * cursor), facecolor="white")
        grid = fig.add_gridspec(1, 9, left=.022, right=.99, top=.925, bottom=.15,
                                width_ratios=[1.42, .72, 2.25, .48, .53, .2, 2.25, .48, .53], wspace=.045)
        axes = [fig.add_subplot(grid[0, i]) for i in range(9)]
        for ax in axes:
            ax.set_ylim(cursor-.79, -.47)
            ax.axis("off")
        labels, pooled, left, n_left, pass_left, _, right, n_right, pass_right = axes
        for ax, title in [(labels, "MED24 partner"), (pooled, "Pooled"), (n_left, "Cells"),
                          (n_right, "Cells"), (pass_left, "Above"), (pass_right, "Above")]:
            ax.set_title(title, loc="left" if ax is labels else "center", fontsize=9,
                         weight="semibold", color=ink, pad=7)
        for heading, y in headings.items():
            labels.text(0, y, heading, va="center", weight="semibold", fontsize=8.4,
                        color="#515B61", transform=labels.get_yaxis_transform())
        for pair_id, y in rows.items():
            row = pairs.loc[pair_id]
            weight = "bold" if pair_id == index_pair else "normal"
            labels.text(.09, y, row.partner, va="center", weight=weight, fontsize=9.3,
                        transform=labels.get_yaxis_transform())
            ratio = row.pooled_min_ratio
            if np.isfinite(ratio):
                printed = f"{ratio:.2f}"
                if float(printed) == 1. and ratio != 1.:
                    printed = f"{ratio:.4f}"
            else:
                printed = "—"
            pooled.text(.5, y, printed, ha="center", va="center", fontsize=8.8,
                        weight="bold" if ratio > 1 else "normal",
                        color=ink if ratio > 1 else muted, transform=pooled.get_yaxis_transform())
        for ax, counts, above, label in [(left, n_left, pass_left, orders[0]),
                                         (right, n_right, pass_right, orders[1])]:
            ax.axis("on")
            ax.set_xlim(lo, hi)
            ax.set_title(label, loc="left", weight="semibold", fontsize=10.6, pad=7)
            ax.spines[["top", "left", "right"]].set_visible(False)
            ax.spines["bottom"].set_color(rule)
            ax.yaxis.set_visible(False)
            ax.xaxis.set_major_locator(MultipleLocator(.5))
            ax.xaxis.set_major_formatter(StrMethodFormatter("{x:g}"))
            ax.tick_params(axis="x", length=2.5, width=.7, labelsize=8, color=rule)
            for tick in [0, 1]:
                ax.text(tick, headings["Both orders"], str(tick), va="center", ha="center",
                        size=7.2, color=muted)
            for heading, group in groups:
                if group.empty or not group.order_eligible.any():
                    continue
                ys = [rows[k] for k in group.index]
                ax.fill_betweenx([min(ys)-.44, max(ys)+.44], 1, hi, color=tint, lw=0)
                for boundary, color, width in [(0, "#ACB8B8", .6), (1, "#94732C", .95)]:
                    ax.vlines(boundary, min(ys)-.44, max(ys)+.44, lw=width, color=color,
                              ls=(0, (2, 2)) if boundary else "solid")
            for pair_id, y in rows.items():
                row = pairs.loc[pair_id]
                canonical_first = row.order_1_construct.startswith("MED24_g1:")
                order = 1 if canonical_first == (label == orders[0]) else 2
                cells = row[f"order_{order}_cells"]
                counts.text(.5, y, f"{int(cells):,}", ha="center", va="center", fontsize=8.6,
                            color=muted, transform=counts.get_yaxis_transform())
                passed = (int((views.loc[(pair_id, label), "min_ratio"] > 1).sum())
                          if row.order_eligible else None)
                above.text(.5, y, f"{passed}/2" if passed is not None else "—",
                           ha="center", va="center", fontsize=8.8, weight="bold" if passed == 2 else "normal",
                           color=ink if passed else muted, transform=above.get_yaxis_transform())
                if not row.order_eligible:
                    ax.text(.5, y, "—", va="center", ha="center", fontsize=8.7, color=muted,
                            transform=ax.get_yaxis_transform())
                    continue
                for half, marker, color, offset in marks:
                    view = views.loc[(pair_id, label, half)]
                    if view.construct != row[f"order_{order}_construct"] or view.double_cells != cells:
                        raise ValueError(f"Guide label or cell count disagrees for {pair_id}, {label}.")
                    ax.plot(view.min_ratio, y+offset, marker=marker, ms=4.7, color=color,
                            markeredgecolor="white", markeredgewidth=.45, zorder=3,
                            gid=f"score_{row.partner}_order{order}_{half}")
        handles = [Line2D([], [], color=color, marker=marker, ls="none", ms=5.2,
                          label=f"Reference half {half}") for half, marker, color, offset in marks]
        handles.append(Line2D([], [], color="#94732C", ls=(0, (2, 2)), lw=1, label="Above-addition cutoff"))
        fig.text(.57, .083, "Ribosome-biogenesis RNA departure (smallest of four cutoff ratios)",
                 ha="center", fontsize=9.5)
        fig.legend(handles=handles, ncol=3, loc="lower center", bbox_to_anchor=(.53, .011),
                   frameon=False, handlelength=1.6, handletextpad=.5, columnspacing=1.8, fontsize=8.5)
        fig.savefig(output_dir / "ribosome-by-med24-order.png", dpi=300)
        fig.savefig(output_dir / "ribosome-by-med24-order.svg", metadata={"Date": None})
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    base = Path("results/med24_partners")
    prior = Path("results/mediator_pairs")
    parser.add_argument("--comparison", type=Path, default=base / "pair-comparison.csv")
    parser.add_argument("--order-views", type=Path, default=base / "order-views.csv")
    parser.add_argument("--reference-comparison", type=Path, default=prior / "pair-comparison.csv")
    parser.add_argument("--reference-views", type=Path, default=prior / "order-views.csv")
    parser.add_argument("--output-dir", type=Path, default=base / "figures")
    args = parser.parse_args()
    plot_partner_orders(args.comparison, args.order_views, args.reference_comparison,
                        args.reference_views, args.output_dir)
