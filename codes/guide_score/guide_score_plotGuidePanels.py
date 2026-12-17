"""Draw matched panel and direct assay comparisons across Wessels guide arrangements."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

from ..rotation_visuals.panel_labels import ASSAYS


def plot_guide_panels(scores_path, contrasts_path, output_dir):
    """Show held-pair ensemble gains and paired intervals in the same standardized RNA units."""
    scores = pd.read_csv(scores_path)
    contrasts = pd.read_csv(contrasts_path)
    if "parent_features" in scores.columns:
        scores = scores.loc[scores.parent_features.eq("common_parents")]
    if "study" in scores.columns:
        scores = scores.loc[scores.study.eq("registered_views")]
    if "study" in contrasts.columns:
        contrasts = contrasts.loc[contrasts.study.eq("registered_views")]
    if "endpoint_group" in scores.columns:
        scores = scores.loc[scores.endpoint_group.eq("All hidden programs")]
    if "endpoint_group" in contrasts.columns:
        contrasts = contrasts.loc[contrasts.endpoint_group.eq("All hidden programs")]
    assays = ["original", "cell_cycle"]
    designs = ["mixed", "opposite"]
    required = ["absolute_gain", "ci_low", "ci_high"]
    scores = scores.loc[scores.model.eq("ensemble") & scores.design.isin(designs) & scores.assay.isin(assays)]
    scores = scores.set_index(["design", "assay"], verify_integrity=True).loc[
        pd.MultiIndex.from_product([designs, assays])]
    contrasts = contrasts.loc[contrasts.model.eq("ensemble") & contrasts.comparison.isin(
        ["panels_mixed", "panels_opposite", "mixed_minus_opposite"])]
    contrasts = contrasts.set_index("comparison", verify_integrity=True).loc[
        ["panels_mixed", "panels_opposite", "mixed_minus_opposite"]]
    data = pd.concat([scores[required], contrasts[required]], ignore_index=True)
    if not np.isfinite(data).all().all() or (data.ci_low > data.ci_high).any():
        raise ValueError("Invalid estimates or intervals in the registered guide comparison.")

    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    ink, light, comparator = "#233537", "#536467", "#48667E"
    style = {"font.family": "DejaVu Sans", "text.color": ink, "axes.labelcolor": ink,
             "xtick.color": light, "ytick.color": ink, "svg.fonttype": "none",
             "svg.hashsalt": "wessels-guide-panel-comparison"}
    # Keep both panels on one scale, with space beyond interval ends for direct annotations.
    bounds = pd.concat([scores[required], contrasts.iloc[:2][required]])
    minimum = min(0., bounds.ci_low.min(), bounds.absolute_gain.min())
    maximum = max(0., bounds.ci_high.max(), bounds.absolute_gain.max())
    span = max(maximum-minimum, 1e-4)
    with plt.rc_context(style):
        fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.22), sharex=True, sharey=True)
        fig.subplots_adjust(left=.164, right=.97, bottom=.355, top=.73, wspace=.18)
        fig.text(.034, .92, "Guide order and panel prediction in Wessels", fontsize=15.5, weight="semibold")
        fig.text(.969, .925, "86 pairs  ·  30 hidden programs", fontsize=9.3, ha="right", color=light)
        axes[0].set_title("Panel gain over parent singles", loc="left", weight="semibold", fontsize=11.5, pad=13)
        axes[1].set_title("E2F + G2/M vs glycolysis + G1/S", loc="left", weight="semibold", fontsize=11.5, pad=13)
        for axis in axes:
            axis.set_xlim(minimum-.08*span, maximum+.19*span)
            axis.set_ylim(1.52, -.49)
            axis.set_axisbelow(True)
            axis.grid(axis="x", color="#E2E8E6", lw=.65)
            axis.axvline(0, lw=1.0, color="#697978")
            axis.spines[["top", "right", "left"]].set_visible(False)
            axis.spines["bottom"].set_color("#9CA9A7")
            axis.xaxis.set_major_locator(MaxNLocator(nbins=5, min_n_ticks=3))
            axis.ticklabel_format(axis="x", style="plain", useOffset=False)
            axis.tick_params(axis="x", labelsize=8.2, pad=4, length=3, color="#95A4A1")
            axis.tick_params(axis="y", length=0, pad=8, labelsize=10.1)
        axes[0].set_yticks([0, 1], ["Mixed orders", "Opposite orders"])
        colors = {assay: ASSAYS[assay][1] for assay in assays}
        rows = []
        for i, design in enumerate(designs):
            for assay, offset in zip(assays, [-.19, .19]):
                rows.append((axes[0], i+offset, scores.loc[(design, assay)], colors[assay], .29))
            rows.append((axes[1], i, contrasts.loc["panels_"+design], comparator, .36))
        for axis, y, row, color, height in rows:
            estimate, lower, upper = row[required]
            axis.barh(y, estimate, height=height, color=color, alpha=.94, zorder=2)
            axis.hlines(y, lower, upper, color=ink, lw=1.05, zorder=3)
            axis.vlines([lower, upper], y-.052, y+.052, color=ink, lw=.95, zorder=3)
            position = max(upper, estimate) + .02*span
            axis.text(position, y, f"{estimate:+.3f}".replace("-", "−"), fontsize=8.75,
                      color=ink, va="center", ha="left")
        fig.text(.568, .240, "Reduction in standardized mean absolute error", ha="center", fontsize=10)
        handles = [Patch(facecolor=colors[assay], label=ASSAYS[assay][0]) for assay in assays]
        fig.legend(handles=handles, loc="center", bbox_to_anchor=(.554, .162),
                   ncols=2, frameon=False, handlelength=1.4, handleheight=.72, fontsize=9)
        gap = contrasts.loc["mixed_minus_opposite"]
        note = (f"E2F advantage, mixed − opposite   {gap.absolute_gain:+.4f}   "
                f"(95% interval {gap.ci_low:+.4f} to {gap.ci_high:+.4f})").replace("-", "−")
        fig.text(.034, .067, note, fontsize=9.1, color=light)
        fig.text(.969, .067, "Penalized ensemble  ·  paired 95% intervals", ha="right", fontsize=8.7, color=light)
        fig.savefig(out / "wessels-guide-panels.png", dpi=300, facecolor="white")
        fig.savefig(out / "wessels-guide-panels.svg", metadata={"Date": None})
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scores", type=Path, default=Path("results/guide_panel_review/scores.csv"))
    parser.add_argument("--contrasts", type=Path, default=Path("results/guide_panel_review/contrasts.csv"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/guide_panel_review/figures"))
    args = parser.parse_args()
    plot_guide_panels(args.scores, args.contrasts, args.output_dir)
