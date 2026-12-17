import pandas as pd
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

from .response_figure_style import FAINT, INK, MUTED, PANEL_COLORS, PANEL_LABELS


def plot_marker_influence(tables: dict[str, pd.DataFrame], panels: dict) -> Figure:
    """Show rank agreement, the number of reversals and the largest named reversal for each omitted gene."""
    summary = tables["omission_summary"].set_index(["panel_id", "marker"])
    detail = tables["marker_omissions"]
    reversed_rows = detail.loc[detail["direction_reversal"]].copy()
    reversed_rows["magnitude"] = reversed_rows["full_score"].abs()
    examples = reversed_rows.sort_values(["magnitude", "target"], ascending=[False, True])
    examples = examples.drop_duplicates(["panel_id", "marker"]).set_index(["panel_id", "marker"])
    groups = [p for p in panels["panels"] if p["role"] == "primary" and len(p["markers"]) == 4]
    peak_reversals = max(1, summary["n_reversals"].max())
    navy = "#194f70"

    figure = Figure(figsize=(13.8, 7.9))
    figure.add_artist(Rectangle((0.035, 0.861), 0.006, 0.094, transform=figure.transFigure,
                                facecolor=navy, edgecolor="none"))
    figure.text(0.052, 0.921, "Which markers change a program score?", size=22, weight="bold", color=navy)
    figure.text(0.052, 0.867, "Each row omits one gene from a four-marker panel and recomputes "
                "the scores for the same single activations.", size=11.8, color=MUTED)
    table = figure.add_axes((0.044, 0.150, 0.914, 0.660))
    table.set(xlim=(0, 1), ylim=(0, 1))
    table.set_axis_off()
    cols = {"panel": 0.006, "marker": 0.161, "rho": 0.339, "bar": 0.383,
            "target": 0.657, "full": 0.853, "reduced": 0.989}
    table.text(0.295, 0.99, "Across all activations", ha="left", va="top",
               fontsize=12, color=navy, weight="bold")
    table.text(cols["target"], 0.99, "Reversal with the largest |full score|", va="top",
               fontsize=12, color=navy, weight="bold")
    fields = [("panel", "Panel", "left"), ("marker", "Omitted gene", "left"), ("rho", "Spearman ρ", "right"),
              ("bar", "Targets reversing sign", "left"), ("target", "Activation", "left"),
              ("full", "Full score", "right"), ("reduced", "Reduced score", "right")]
    for key, column, align in fields:
        table.text(cols[key], 0.889, column, ha=align, va="center", size=10.2, color=MUTED, weight="bold")
    next_row = 0.809
    step = 0.064
    for panel in groups:
        panel_id = panel["id"]
        color = PANEL_COLORS[panel_id]
        table.plot([0, 1], [next_row + 0.039] * 2, color=FAINT, linewidth=1.2)
        table.text(cols["panel"], next_row, PANEL_LABELS[panel_id].replace(" ", "\n", 1),
                   color=color, weight="bold", size=12.5, va="top")
        for marker in panel["markers"]:
            y = next_row
            key = (panel_id, marker)
            row = summary.loc[key]
            table.text(cols["marker"], y, marker, va="center", size=11, weight="bold")
            table.text(cols["rho"], y, f"{row.spearman:.3f}", ha="right", va="center", size=11)
            width = 0.166 * row.n_reversals / peak_reversals
            table.barh(y, width, left=cols["bar"], height=0.032, color=color, alpha=0.88)
            table.text(cols["bar"] + width + 0.011, y, f"{int(row.n_reversals)}/{int(row.n_targets)}",
                       va="center", size=10.5)
            if key in examples.index:
                case = examples.loc[key]
                table.text(cols["target"], y, str(case.target), va="center", size=11)
                table.text(cols["full"], y, f"{case.full_score:+.3f}", va="center", ha="right", size=11)
                table.text(cols["reduced"], y, f"{case.reduced_score:+.3f}", va="center", ha="right", size=11)
            else:
                table.text(cols["target"], y, "None", va="center", size=11, color=MUTED)
            next_row -= step
        next_row -= 0.019
    figure.text(0.050, 0.102, "Spearman ρ compares target rankings with and without the gene. A reversal means the two "
                "scores have opposite signs. Bar lengths count reversals on a common scale.", fontsize=10, color=MUTED)
    figure.text(0.050, 0.057, "The named example in each row has the largest absolute full score among reversals "
                "for that omission. Both scores are mean log₂ shifts relative to matched S controls.", fontsize=10, color=MUTED)
    return figure
