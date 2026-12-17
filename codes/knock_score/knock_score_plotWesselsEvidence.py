from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, PathPatch
from matplotlib.path import Path as Curve


def plot_wessels_evidence(root: Path) -> Figure:
    """Draw six THP-1 RNA correlations alongside separate assays of one published target pair."""
    folder = root / "results/wessels_replication"
    scores = pd.read_csv(folder / "ensemble.csv")
    edges = pd.read_csv(folder / "relationships.csv").query("model == 'addition'")
    panels = ["g1s_replication", "myeloid_phagocyte_signature", "cytosolic_ribosomal_proteins",
              "glycolytic_enzymes"]
    shifts = scores.pivot(index=["target_a", "target_b"], columns="panel_id", values="observed_shift")
    if (shifts.shape != (136, 4) or set(shifts) != set(panels) or shifts.isna().any().any()
            or len(edges) != 6 or not edges.n_pairs.eq(136).all()):
        raise ValueError("Expected four complete THP-1 programs over 136 pairs.")
    measured = shifts[panels].corr(method="spearman")
    rho = {}
    for row in edges.itertuples():
        key = tuple(sorted((panels.index(row.program_a), panels.index(row.program_b))))
        if key in rho or key[0] == key[1] or not np.isclose(measured.iloc[key], row.observed_rho, atol=1e-10, rtol=0):
            raise ValueError("The reported RNA network disagrees with the measured shifts.")
        rho[key] = row.observed_rho
    case, = scores.loc[(scores.target_a == "HDAC3") & (scores.target_b == "KDM1A")
                       & (scores.panel_id == panels[1])].itertuples()
    if not np.isclose(case.single_a_score + case.single_b_score, case.addition):
        raise ValueError("The sum of the two single responses changed.")

    ink, muted, rule = "#172c38", "#47626f", "#d8e3e8"
    pos, neg, gold = "#008274", "#be4b20", "#8e5b03"
    fig = Figure(figsize=(15.8, 8.3), facecolor="white")
    fig.text(.038, .923, "Replication and phagocyte RNA tend to move in opposite directions in THP-1",
             size=21, weight="bold", color=ink)
    fig.text(.039, .870, "Wessels   /   136 double knockdowns   /   Six correlations across pairs and a published example measured two ways",
             size=12, color=muted)
    fig.add_artist(Line2D([.038, .962], [.834] * 2, lw=1.1, color=rule))
    fig.add_artist(Line2D([.594] * 2, [.153, .798], lw=1, color=rule))
    fig.text(.039, .777, "A    Measured program relationships", weight="bold", size=15, color=ink)
    fig.text(.622, .777, "B    HDAC3 + KDM1A", weight="bold", size=15, color=ink)
    fig.text(.039, .732, "Spearman ρ between RNA shifts. Thicker arcs indicate stronger associations.",
             size=10.8, color=muted)
    fig.text(.622, .732, "Each chart uses its own scale and assay reference.", size=10.8, color=muted)

    graph = fig.add_axes([.035, .251, .539, .456], xlim=(0, 1), ylim=(0, 1))
    graph.set_axis_off()
    x = [.105, .365, .635, .895]
    baseline = .425
    for i, j, height in [(0, 3, .486), (0, 2, .336), (0, 1, .193),
                         (1, 3, -.342), (1, 2, -.196), (2, 3, -.196)]:
        value = rho[i, j]
        color = pos if value >= 0 else neg
        width = 1.6 + 9 * abs(value)
        top = baseline + 4 * height / 3
        arc = Curve([(x[i], baseline), (x[i], top), (x[j], top), (x[j], baseline)],
                    [Curve.MOVETO, Curve.CURVE4, Curve.CURVE4, Curve.CURVE4])
        if (i, j) == (0, 1):
            graph.add_patch(PathPatch(arc, fill=False, lw=width + 6, edgecolor="#f7ce73"))
        graph.add_patch(PathPatch(arc, fill=False, lw=width, edgecolor=color))
        graph.text((x[i] + x[j]) / 2, baseline + height, f"{value:+.2f}".replace("-", "−"),
                   size=12, weight="bold", va="center", ha="center", color=color,
                   bbox={"boxstyle": "round,pad=.23", "facecolor": "white", "edgecolor": "none"})
    nodes = [("G1/S", "4 genes", "#f1f0fa", "#5e5194"), ("Phagocyte", "15 genes", "#e2f4ee", "#126958"),
             ("Ribosomal", "76 genes", "#f9eaf2", "#a24374"), ("Glycolysis", "9 genes", "#e2f1fa", "#21608e")]
    for center, (name, count, fill, stroke) in zip(x, nodes):
        graph.add_patch(FancyBboxPatch((center - .099, baseline - .078), .198, .156,
                        boxstyle="round,pad=0,rounding_size=.023", facecolor=fill, lw=1.7, edgecolor=stroke))
        graph.text(center, baseline + .022, name, size=12, weight="bold", va="center", ha="center", color=stroke)
        graph.text(center, baseline - .032, count, size=9.8, va="center", ha="center", color=ink)
    for j, (label, color) in enumerate([("Positive", pos), ("Negative", neg)]):
        y = .215 - .09 * j
        graph.plot([.01, .066], [y, y], lw=4, solid_capstyle="round", color=color)
        graph.text(.087, y, label, color=color, va="center", size=10.5, weight="bold")
    fig.add_artist(Line2D([.042, .068], [.232] * 2, lw=9, color="#f7ce73", solid_capstyle="round"))
    fig.add_artist(Line2D([.042, .068], [.232] * 2, lw=4, color=neg, solid_capstyle="round"))
    fig.text(.081, .232, "Related evidence from a separate THP-1 study", color=gold, va="center",
             size=11.5, weight="bold")
    fig.text(.04, .183, "During macrophage differentiation, fewer cells entered S phase as macrophage\n"
             "markers rose. Gažová et al. (2020) studied a different stimulus and gene set.",
             linespacing=1.38, color=ink, size=10.6, va="center")

    # Wessels et al., Fig. 4c and accompanying text, in the displayed target order.
    assays = [("CD11b surface protein   ·   published log₂ fold change", [.53, 2.41, 2.85], 3.0),
              ("Phagocyte RNA   ·   mean log₂ shift in this study",
               [case.single_a_score, case.single_b_score, case.observed_shift], 1.2)]
    for idx, (title, values, limit) in enumerate(assays):
        y = .666 - idx * .253
        fig.text(.622, y, title, color=ink, weight="bold", size=11.7)
        ax = fig.add_axes([.695, y - .169, .252, .148], xlim=(0, limit * 1.16), ylim=(-.5, 2.5))
        ax.set_axis_off()
        for j, (name, value) in enumerate(zip(["HDAC3", "KDM1A", "Both"], values)):
            color = ["#7493a9", "#7493a9", "#254969"][j]
            ax.barh(2 - j, value, height=.50, color=color)
            ax.text(-.025 * limit, 2 - j, name, ha="right", va="center", color=ink, size=10.6,
                    weight="bold" if j == 2 else "normal")
            ax.text(value + .025 * limit, 2 - j, f"{value:+.2f}", va="center", color=ink, size=11,
                    weight="bold" if j == 2 else "normal")
        ax.axvline(0, color="#8ca1ab", lw=1)
    fig.text(.622, .183, f"The RNA shift for the double ({case.n_cells} cells) exceeded either\n"
             f"single and fell below their sum ({case.addition:+.2f}).",
             size=10.6, va="center", linespacing=1.38, color=ink)
    fig.add_artist(Line2D([.038, .962], [.119] * 2, lw=1.1, color=rule))
    fig.text(.039, .075, "Wessels et al. (2023), Fig. 4c–d, confirmed increased CD11b and CD14 by flow cytometry after dual knockdown. "
             "Our RNA panel excludes both markers.", size=10.5, color=ink)
    fig.text(.039, .035, "The target experiment and the differentiation study provide biological context. "
             "Neither independently validates a specific RNA correlation or establishes its causal direction.",
             size=10.2, color=muted)
    return fig
