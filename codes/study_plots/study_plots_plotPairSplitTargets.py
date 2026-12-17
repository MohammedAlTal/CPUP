import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

from .response_figure_style import FAINT, INK, MUTED


def plot_pair_split_targets(targets: pd.DataFrame) -> Figure:
    """Group target names by split membership and label the number of pairs containing each target."""
    counts = targets.set_index("target", verify_integrity=True)[["development_pairs", "test_pairs"]].sort_index()
    values = counts.to_numpy()
    if counts.empty or not np.isfinite(values).all() or (values < 0).any() or (values != np.floor(values)).any():
        raise ValueError("Target incidence counts must be nonnegative integers for a nonempty target list.")
    totals = counts.sum()
    if (totals % 2 != 0).any():
        raise ValueError("Counts must include both distinct parents of each eligible double activation.")
    n_development, n_test = (totals // 2).astype(int)
    in_dev = counts["development_pairs"].gt(0)
    in_test = counts["test_pairs"].gt(0)
    both = counts.loc[in_dev & in_test]
    dev_only = counts.loc[in_dev & ~in_test]
    test_only = counts.loc[~in_dev & in_test]
    neither = counts.loc[~in_dev & ~in_test]
    navy, teal, amber = "#194f70", "#176b65", "#955023"

    figure = Figure(figsize=(16, 8.9), facecolor="white")
    figure.add_artist(Rectangle((0.032, 0.851), 0.006, 0.104, transform=figure.transFigure,
                                facecolor=navy, edgecolor="none"))
    figure.text(0.049, 0.919, "Which targets appear in the Norman pair split?", color=navy,
                size=23.5, weight="bold")
    figure.text(0.049, 0.856, f"{len(counts)} targets   ·   {n_development} development pairs   ·   "
                f"{n_test} locked test pairs", color=MUTED, size=14)

    # Share a row height across lists, allowing space for the second heading in the last column.
    test_rows = (len(test_only) + 1) // 2
    neither_rows = (len(neither) + 2) // 3
    right_rows = test_rows + neither_rows + 4
    rows = max(1, (len(both) + 1) // 2, (len(dev_only) + 1) // 2, right_rows)
    step = min(0.0338, 0.619 / rows)
    top = 0.775
    right_lower = top - (test_rows + 3.75) * step
    groups = [
        ("Both sets", both, 0.037, top, navy, 2, True),
        ("Development only", dev_only, 0.353, top, teal, 2, True),
        ("Test only", test_only, 0.669, top, amber, 2, True),
        ("Neither set", neither, 0.669, right_lower, MUTED, 3, False),
    ]
    width = 0.29
    for title, subset, left, y_top, color, n_columns, show_counts in groups:
        figure.text(left, y_top, title, size=15.7, weight="bold", color=color, va="center")
        figure.text(left + width, y_top, f"{len(subset)} targets", size=12, color=MUTED,
                    ha="right", va="center")
        figure.add_artist(Rectangle((left, y_top - 0.022), width, 0.002, transform=figure.transFigure,
                                    facecolor=color, edgecolor="none"))
        if not show_counts:
            figure.text(left, y_top - 0.046, "Zero development and zero test pairs for every target below.",
                        size=9.1, color=MUTED, va="center")
        column_width = width / n_columns
        for i, positions in enumerate(np.array_split(np.arange(len(subset)), n_columns)):
            x = left + i * column_width
            dev_x, test_x = x + 0.67 * column_width, x + 0.87 * column_width
            if show_counts and len(positions):
                figure.text(x, y_top - 0.047, "Target", color=MUTED, size=9.4, weight="bold", va="center")
                figure.text(dev_x, y_top - 0.047, "Dev", color=teal, size=9.4,
                            weight="bold", ha="center", va="center")
                figure.text(test_x, y_top - 0.047, "Test", color=amber, size=9.4,
                            weight="bold", ha="center", va="center")
            for row_number, row in enumerate(subset.iloc[positions].itertuples()):
                y = y_top - 0.079 - row_number * step
                if row_number % 2 == 0:
                    figure.add_artist(Rectangle((x - 0.002, y - step * 0.46), column_width - 0.003,
                                                step * 0.92, transform=figure.transFigure,
                                                facecolor="#f3f6f7", edgecolor="none", zorder=0))
                figure.text(x, y, row.Index, size=10.8, color=INK, va="center")
                if show_counts:
                    for xpos, value, active_color in ((dev_x, row.development_pairs, teal),
                                                      (test_x, row.test_pairs, amber)):
                        figure.text(xpos, y, str(int(value)), color=active_color if value else MUTED,
                                    weight="bold" if value else "normal", size=10.7,
                                    ha="center", va="center")
    figure.add_artist(Rectangle((0.037, 0.091), 0.922, 0.0016, transform=figure.transFigure,
                                facecolor=FAINT, edgecolor="none"))
    figure.text(0.037, 0.054, "Dev and Test count distinct double-activation pairs containing the named target. "
                "A pair contributes once to each of its two parent genes.",
                size=11, color=MUTED, va="center")
    return figure
