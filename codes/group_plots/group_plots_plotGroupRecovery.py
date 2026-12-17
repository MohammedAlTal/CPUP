"""Draw the local sample sizes needed to recover group-specific cross-screen accuracy."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

from ..local_adaptation.budgets import BUDGETS
from ..rotation_visuals.panel_labels import GROUPS


def plot_group_recovery(summary_path, output_dir):
    """Compare sustained mean crossings and joint 95% support for six groups in both screens."""
    fields = ("first_sustained_budget", "first_supported_budget")
    data = pd.read_csv(summary_path, dtype={key: str for key in fields})
    primary = data.loc[data.assay.eq("original")].set_index(
        ["source", "destination", "endpoint_group"], verify_integrity=True)
    directions = [("norman", "wessels"), ("wessels", "norman")]
    if set(primary.index) != {(s, d, g) for s, d in directions for g in GROUPS}:
        raise ValueError("The primary heatmap requires all six groups in each transfer direction.")
    scale = LinearSegmentedColormap.from_list(
        "ochre_to_wine", ["#faf3e7", "#efcd93", "#d99258", "#b35e48", "#7a3647"])
    norm = Normalize(0, primary.full_n_local_max.max())
    ink, muted = "#242c32", "#52606a"
    style = {"font.family": "DejaVu Sans", "text.color": ink,
             "svg.fonttype": "none", "svg.hashsalt": "cdse-group-recovery"}
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)

    with plt.rc_context(style):
        fig = plt.figure(figsize=(9.55, 5.5))
        grid = fig.add_gridspec(1, 3, left=.043, right=.966, top=.705, bottom=.177,
                                width_ratios=(2.57, 2.12, 2.12), wspace=.12)
        fig.text(.043, .954, "Local doubles needed for 90% recovery", va="top",
                 fontsize=17.3, weight="semibold")
        fig.text(.043, .881, "Glycolysis + G1/S measured panel  ·  30 hidden RNA programs",
                 fontsize=10.4, color=muted)
        row_labels = fig.add_subplot(grid[0, 0])
        row_labels.set(xlim=(0, 1), ylim=(len(GROUPS), 0))
        row_labels.axis("off")
        row_labels.text(0, 1.028, "Hidden program group", transform=row_labels.transAxes,
                        va="bottom", fontsize=9, color=muted)
        row_labels.text(.99, 1.028, "Programs", transform=row_labels.transAxes,
                        ha="right", va="bottom", fontsize=9, color=muted)
        for index, (group, (_, name, count)) in enumerate(GROUPS.items()):
            if set(primary.xs(group, level="endpoint_group").n_programs) != {count}:
                raise ValueError(f"Unexpected number of hidden programs for {group}.")
            row_labels.text(0, index+.5, name.replace(" and ", " & "), fontsize=10.4, va="center")
            row_labels.text(.99, index+.5, str(count), ha="right", va="center",
                            color=muted, fontsize=10.4)

        for col, (source, destination) in enumerate(directions, start=1):
            ax = fig.add_subplot(grid[0, col])
            ax.set(xlim=(0, 2), ylim=(len(GROUPS), 0))
            ax.axis("off")
            ax.text(.5, 1.163, f"{source.title()} → {destination.title()}", ha="center",
                    transform=ax.transAxes, va="bottom", fontsize=12.1, weight="semibold")
            ax.plot([0, 1], [1.122]*2, transform=ax.transAxes, color="#c7cbcc",
                    clip_on=False, lw=.65)
            for j, label in enumerate(["Average", "Joint 95% support"]):
                ax.text((j+.5)/2, 1.028, label, ha="center", va="bottom",
                        transform=ax.transAxes, fontsize=9, color=muted)
            block = primary.loc[(source, destination)]
            for i, group in enumerate(GROUPS):
                row = block.loc[group]
                for j, field in enumerate(fields):
                    code = row[field]
                    if code in ("unreached", "undefined"):
                        label = "Not reached" if code == "unreached" else "No positive gap"
                        bg = "#f0f1f0" if code == "unreached" else "#e3e9ee"
                        text_color, font, weight = muted, 9.3, "normal"
                    else:
                        if code not in BUDGETS:
                            raise ValueError(f"Unknown calibration budget {code}.")
                        low, high = ((int(row.full_n_local_min), int(row.full_n_local_max))
                                     if code == "full" else (int(code), int(code)))
                        label = str(low) if low == high else f"{low}–{high}"
                        bg = scale(norm((low + high)/2))
                        luminance = np.dot([.2126, .7152, .0722],
                                           ((np.array(bg[:3]) + .055)/1.055)**2.4)
                        text_color = "#ffffff" if luminance < .175 else "#281e1d"
                        font, weight = 13.2, "semibold"
                    ax.add_patch(Rectangle((j+.008, i+.012), .984, .976, facecolor=bg, lw=0))
                    ax.text(j+.5, i+.5, label, ha="center", va="center", color=text_color,
                            fontsize=font, weight=weight)

        legend = fig.add_axes([.043, .075, .225, .022])
        bar = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=scale), cax=legend,
                           orientation="horizontal", ticks=[0, 32, 64, 96])
        bar.outline.set_visible(False)
        bar.ax.tick_params(labelsize=8.3, length=2, pad=1.5, colors=muted)
        fig.text(.282, .086, "Labeled local doubles", fontsize=9, va="center", color=muted)
        fig.text(.966, .086, "Ranges use all training pairs available in each fold.",
                 fontsize=8.5, va="center", color=muted, ha="right")
        fig.savefig(output / "group-recovery.png", dpi=300, facecolor="white")
        fig.savefig(output / "group-recovery.svg", metadata={"Date": None})
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", type=Path, default=Path("results/group_adaptation/group-recovery.csv"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/group_adaptation/figures"))
    args = parser.parse_args()
    plot_group_recovery(args.summary, args.output_dir)
