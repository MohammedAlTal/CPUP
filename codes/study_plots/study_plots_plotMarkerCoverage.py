import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.patches import Patch, Rectangle
from matplotlib.ticker import MaxNLocator

from .response_figure_style import FAINT, INK, MUTED, PANEL_LABELS


def plot_marker_coverage(panels: dict, evidence: pd.DataFrame) -> Figure:
    """Count candidate classifications by panel and show four named genes at the expression thresholds."""
    values = evidence.set_index("marker", verify_integrity=True)
    primary = {marker for p in panels["panels"] if p["role"] == "primary" for marker in p["markers"]}
    categories = pd.Series("Low expression", index=values.index)
    categories.loc[values["eligible"]] = "Other eligible"
    categories.loc[values.index.isin(primary)] = "Primary marker"
    categories.loc[values["direct_screen_target"]] = "Direct screen target"
    colors = {"Primary marker": "#24597a", "Other eligible": "#b9d7d0",
              "Low expression": "#dededb", "Direct screen target": "#a75637"}
    names = {**PANEL_LABELS, "complement_surface": "Complement / surface",
             "hematopoietic_regulators": "Hematopoietic regulators"}
    groups = panels["panels"]
    counts = pd.DataFrame([categories.loc[p["candidates"]].value_counts() for p in groups]).fillna(0)
    counts = counts.reindex(columns=colors, fill_value=0).astype(int)
    navy = "#194f70"

    figure = Figure(figsize=(13.8, 6.9))
    figure.add_artist(Rectangle((0.035, 0.84), 0.006, 0.102, transform=figure.transFigure,
                                facecolor=navy, edgecolor="none"))
    figure.text(0.052, 0.906, "Baseline marker coverage in K562", size=22, weight="bold", color=navy)
    figure.text(0.052, 0.845, f"{len(values)} candidate genes across {len(groups)} sets, measured in "
                f"{int(values['n_s'].iloc[0]):,} S controls", size=12, color=MUTED)
    figure.text(0.047, 0.745, "Marker counts by candidate set", size=14, weight="bold", color=INK)
    figure.text(0.555, 0.745, "How individual genes met the cutoffs", size=14, weight="bold", color=INK)
    axis = figure.add_axes((0.184, 0.289, 0.333, 0.386))
    y = np.arange(len(groups))
    left = np.zeros(len(groups))
    for category, color in colors.items():
        amounts = counts[category].to_numpy()
        axis.barh(y, amounts, left=left, height=0.67, color=color, edgecolor="white", linewidth=1.0)
        for position in np.flatnonzero(amounts):
            text_color = "white" if category in {"Primary marker", "Direct screen target"} else INK
            axis.text(left[position] + amounts[position] / 2, y[position], str(amounts[position]),
                      ha="center", va="center", size=10, color=text_color, weight="bold")
        left += amounts
    axis.set_yticks(y, [names[p["id"]] for p in groups], fontsize=10.5)
    axis.set_ylim(len(groups) - 0.52, -0.52)
    axis.set_xlim(0, counts.sum(axis=1).max() + 0.15)
    axis.xaxis.set_major_locator(MaxNLocator(nbins=6, integer=True))
    axis.set_xlabel("Number of genes", labelpad=6)
    axis.tick_params(axis="y", length=0, pad=7)
    axis.spines["left"].set_visible(False)
    axis.grid(axis="x", color=FAINT, lw=0.7)
    axis.set_axisbelow(True)

    table = figure.add_axes((0.555, 0.29, 0.397, 0.42))
    table.set(xlim=(0, 1), ylim=(0, 1))
    table.set_axis_off()
    cols = (0.014, 0.327, 0.512, 0.711, 0.987)
    for x, label, align in zip(cols, ["Gene", "Detected", "CPM", "Lanes", "Role"],
                               ["left", "right", "right", "right", "right"], strict=True):
        table.text(x, 0.89, label, ha=align, va="center", color=MUTED, size=10, weight="bold")
    table.plot([0, 1], [0.81, 0.81], color=navy, linewidth=1.2)
    roles = {m: p["role"] for p in groups for m in p["markers"]}
    for i, row in enumerate(values.loc[["TAP2", "SOCS3", "HLA-B", "AHSP"]].itertuples()):
        y_text = 0.71 - 0.188 * i
        role = roles.get(row.Index, "omitted")
        table.text(cols[0], y_text, row.Index, va="center", weight="bold", size=11.5)
        for x, cell in zip(cols[1:4], [f"{row.detection_percent:.2f}%", f"{row.pooled_cpm:.2f}",
                                     f"{row.lanes_passing}/{row.lanes_total}"], strict=True):
            table.text(x, y_text, cell, ha="right", va="center", size=11)
        table.text(cols[4], y_text, role.capitalize(), ha="right", va="center", size=10.3,
                   color=navy if role == "primary" else MUTED)
        table.plot([0, 1], [y_text - 0.092] * 2, color=FAINT, linewidth=0.8)
    figure.text(0.555, 0.23, "Detection counts controls with a positive gene count.\n"
                "The lane fraction shows how many lanes met both expression cutoffs.", size=10, color=MUTED, va="center")

    handles = [Patch(facecolor=color, label=f"{category} ({int(counts[category].sum())})")
               for category, color in colors.items()]
    figure.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.040, 0.113), ncol=4,
                  frameon=False, fontsize=10.4, handlelength=1.2, handletextpad=0.45, columnspacing=1.65)
    figure.text(0.047, 0.062, "Eligibility requires at least 5% detection and 1 pooled count per million (CPM). "
                "Direct screen targets have their own category regardless of expression.", size=10, color=MUTED)
    return figure
