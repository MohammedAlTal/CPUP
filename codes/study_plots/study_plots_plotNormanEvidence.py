from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.patches import Circle, Rectangle


def plot_norman_evidence(root: Path) -> Figure:
    """Separate evidence for six RNA correlations from a published genetic interaction."""
    source = root / "results" / "development_addition"
    scores = pd.read_csv(source / "development-addition.csv")
    markers = pd.read_csv(source / "development-marker-effects.csv")
    nodes = {
        "g1s_replication": (1.83, 5.96, "G1/S\nreplication", "#DCEAFE", "#194F8D"),
        "glycolytic_enzymes": (6.92, 5.96, "Glycolytic\nenzymes", "#FFEAC5", "#86490A"),
        "erythroid_output": (6.92, 3.23, "Erythroid\noutput", "#F6D9EF", "#862F70"),
        "mhci_loading": (1.83, 3.23, "MHC-I\nloading", "#CBF0E7", "#065C52"),
    }
    data = scores.pivot(index=["target_a", "target_b"], columns="panel_id", values="observed_shift")
    if data.shape != (104, 4) or set(data) != set(nodes) or not np.isfinite(data).all().all():
        raise ValueError("Expected complete measured shifts for 104 Norman development pairs.")
    rho = data.rank().corr()
    if not np.isfinite(rho).all().all():
        raise ValueError("All four programs must have variable shifts.")
    pair = ("CBL", "CNN1", "erythroid_output")
    keys = ["target_a", "target_b", "panel_id"]
    row = scores.set_index(keys, verify_integrity=True).loc[pair]
    observed = markers.set_index(keys + ["marker"], verify_integrity=True).sort_index().loc[pair]
    expected_markers = {"GYPA", "SLC25A37", "ALAS2", "ANK1"}
    shifts = observed.log2_shift
    a, b, total = row.single_a_score, row.single_b_score, row.observed_shift
    if (set(shifts.index) != expected_markers or not np.isfinite(shifts).all()
            or not np.isclose(shifts.mean(), total) or not np.isclose(a + b, row.additive_score)
            or not (0 < a < a + b < total)):
        raise ValueError("Unexpected CBL + CNN1 marker set or additive contrast.")

    # Compare the same two markers reported in Norman et al. (2019), Fig. 3 and accompanying text.
    published = {"SLC25A37": 13, "GYPA": 2}
    ink, slate, faint = "#172C38", "#49616E", "#D4E1E6"
    teal, orange, gold = "#007C78", "#B8451F", "#F5CC60"
    fig = Figure(figsize=(16, 9.5), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 16), ylim=(0, 9.5))
    ax.set_axis_off()
    center = {"va": "center", "ha": "center"}
    bold = {"weight": "bold", "color": ink}
    ax.text(.52, 8.85, "Which program relationships have support in the literature?", size=23, **bold)
    ax.text(.54, 8.38, "Norman K562    /    RNA responses to double activation    /    104 development pairs",
            size=12, color=slate)
    for x, label, color in [(12.51, "Positive", teal), (14.05, "Negative", orange)]:
        ax.plot([x, x + .37], [8.44] * 2, color=color, lw=4, solid_capstyle="round")
        ax.text(x + .49, 8.44, label, color=color, size=11, weight="bold", va="center")
    ax.plot([.54, 15.46], [8.08] * 2, color=faint, lw=1)
    ax.plot([8.67] * 2, [1.28, 7.83], color=faint, lw=1)
    ax.text(.54, 7.60, "A    Co-response across pairs", size=16.2, **bold)
    ax.text(.54, 7.24, "Edges show Spearman ρ. Thicker lines indicate stronger associations.",
            color=slate, size=11)

    # Bridge the two diagonals and place each signed label away from the crossing.
    fractions = {(0, 2): .30, (1, 3): .30}
    highlights = {(0, 1): "1", (1, 2): "2"}
    for i, j in combinations(range(4), 2):
        first, second = list(nodes)[i], list(nodes)[j]
        x, y = nodes[first][:2]
        u, v = nodes[second][:2]
        value = rho.loc[first, second]
        color = teal if value > 0 else orange
        width = 1 + 13 * abs(value)
        note = highlights.get((i, j))
        ax.plot([x, u], [y, v], color=gold if note else "white", lw=width + 6, zorder=1)
        ax.plot([x, u], [y, v], color=color, lw=width, zorder=1)
        f = fractions.get((i, j), .5)
        xx, yy = (1 - f) * x + f * u, (1 - f) * y + f * v
        ax.text(xx, yy, f"{value:+.3f}".replace("-", "−"), size=12.3, weight="bold",
                color=color, **center, zorder=3,
                bbox={"boxstyle": "round,pad=.24", "fc": "white", "ec": gold if note else "none", "lw": 1.4})
        if note:
            label_x, label_y = (xx, yy + .37) if i == 0 else (xx + .67, yy)
            ax.add_patch(Circle((label_x, label_y), .135, fc=gold, ec="none", zorder=4))
            ax.text(label_x, label_y, note, size=10, **bold, **center, zorder=5)
    for x, y, label, fill, edge in nodes.values():
        ax.add_patch(Circle((x, y), .655, fc=fill, ec=edge, lw=1.7, zorder=4))
        ax.text(x, y, label, weight="bold", size=11, color=edge, linespacing=1.18, **center, zorder=5)

    ax.plot([.57, 1.05], [2.13] * 2, color=gold, lw=9, solid_capstyle="round")
    ax.plot([.57, 1.05], [2.13] * 2, color=ink, lw=3, solid_capstyle="round")
    ax.text(1.24, 2.13, "Similar direction in separate K562 studies", size=11.4, va="center", **bold)
    notes = ["Proliferation and glycolytic activity fell together after treatment.",
             "Glycolytic flux was lower after erythroid differentiation."]
    for k, note in enumerate(notes, 1):
        y = 2.11 - .375 * k
        ax.add_patch(Circle((.69, y), .125, fc=gold, ec="none"))
        ax.text(.69, y, str(k), size=9.8, **center, **bold)
        ax.text(.96, y, note, color=ink, size=10.8, va="center")

    ax.text(9.08, 7.60, "B    A published genetic interaction", size=16.2, **bold)
    ax.text(9.08, 7.24, f"CBL + CNN1    /    {int(row.n_cells)} K562 cells    /    Norman et al. [3]",
            color=slate, size=11)
    ax.text(9.08, 6.62, "Erythroid RNA shift relative to control", size=12.5, **bold)
    ax.text(15.46, 6.62, "log₂ units", size=10.5, color=slate, ha="right")
    x0, scale = 10.36, 4.23 / total
    for y, label, value in [(6.05, "Sum of\nsingles", a + b), (5.28, "Measured\ndouble", total)]:
        ax.text(9.08, y, label, size=10.7, color=ink, va="center")
        ax.text(15.46, y, f"{value:+.3f}", size=12.1, **bold, va="center", ha="right")
    for y, left, value, fill, gene in [(6.05, 0, a, "#305988", "CBL"),
                                       (6.05, a, b, "#537EAB", "CNN1"),
                                       (5.28, 0, total, "#863C77", "CBL + CNN1")]:
        ax.add_patch(Rectangle((x0 + left * scale, y - .235), value * scale, .47, fc=fill, ec="white"))
        text = gene if not left and value == total else f"{gene}  {value:+.3f}"
        ax.text(x0 + (left + value / 2) * scale, y, text, size=10, color="white", weight="bold", **center)
    ax.plot([x0 + (a + b) * scale] * 2, [5.00, 6.33], color=ink, lw=1.2, ls=(0, (2.5, 2)))
    ax.text(9.08, 4.63, f"The double was {total - a - b:.3f} log₂ units above the sum.",
            color="#78306B", size=11.6, weight="bold")
    ax.plot([9.08, 15.46], [4.27] * 2, color=faint, lw=.9)
    ax.text(9.08, 3.83, "Two erythroid markers in the same screen", size=12.5, **bold)
    ax.text(9.08, 3.46, "Fold change relative to control", color=slate, size=10.7)
    for x, label in [(9.08, "Marker"), (12.96, "Published [3]"), (15.36, "Our estimate")]:
        ax.text(x, 2.98, label, size=10.5, weight="bold", color=slate, ha="left" if x == 9.08 else "right")
    for k, (marker, value) in enumerate(published.items()):
        y = 2.53 - k * .49
        ax.plot([9.08, 15.46], [y + .27] * 2, color=faint, lw=.75)
        ax.text(9.08, y, marker, size=12, va="center", style="italic", color=ink)
        ax.text(12.96, y, f"{value}×", size=12, color=ink, va="center", ha="right")
        ax.text(15.36, y, f"{2 ** shifts[marker]:.2f}×", size=12, **bold, va="center", ha="right")
    ax.text(9.08, 1.40, "Agreement checks how we scored the original data.", size=11, color=slate)
    ax.plot([.54, 15.46], [1.03] * 2, color=faint, lw=1)
    ax.text(.54, .68, "No study reviewed independently replicated these six RNA correlations. "
            "An association between programs cannot establish activation or inhibition.", size=10.7, **bold)
    ax.text(.54, .28, "[1] Gao et al. (2020)   •   PMID 32546972         [2] Mochizuki et al. (2026)   •   PMID 41173783"
            "         [3] Norman et al. (2019)   •   Fig. 3   •   PMID 31395745", size=10.1, color=slate)
    return fig
