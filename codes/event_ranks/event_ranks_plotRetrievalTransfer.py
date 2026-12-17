from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle


def plot_retrieval_transfer(root: Path) -> Figure:
    """Compare rankers within each labeling rule and isolate the gain from partner weighting."""
    methods = {
        "no_change": ("No change", "Size of the parent sum"),
        "product": ("Parent product", "Size of the product"),
        "sum_ridge": ("Sum-only ridge", "Correction from the sum"),
        "ridge": ("Gene-wise ridge", "Three parent features"),
        "sum_tail": ("Sum classifier", "Sum and gene statistics"),
        "singles_tail": ("Both singles", "Add both parent profiles"),
        "unweighted": ("Equal weights", "Add past residuals"),
        "partner": ("Partner weighting", "Add partner similarity"),
    }
    endpoints = {
        "published": ("Norman", "Published labels", "Large deviations from addition", "#00766B"),
        "concordant": ("Wessels", "Both orientations", "Large twice, with matching sign", "#774386"),
        "second_only": ("Wessels", "Second orientation only", "Large on the separate readout", "#B34D1B"),
    }
    frame = pd.read_csv(root / "results/interaction_retrieval/summary.csv")
    keep = frame.endpoint.isin(endpoints) & frame.method.isin(methods)
    index = pd.MultiIndex.from_product([list(methods), list(endpoints)], names=["method", "endpoint"])
    rows = frame.loc[keep].set_index(["method", "endpoint"], verify_integrity=True).reindex(index)
    scores = rows.average_precision.unstack().loc[list(methods), list(endpoints)]
    rates = rows.prevalence.unstack().loc[list(methods), list(endpoints)]
    if (not scores.ge(0).all().all() or not scores.le(1).all().all()
            or not rates.gt(0).all().all() or not rates.le(1).all().all()
            or not np.allclose(rates.to_numpy(), rates.iloc[0].to_numpy(), atol=1e-12, rtol=0)):
        raise ValueError("Expected eight complete AP scores and one positive fraction per endpoint.")

    ink, muted, rule = "#172C38", "#49616E", "#D5E0E6"
    fig = Figure(figsize=(15.2, 8.55), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 15.2), ylim=(0, 8.55))
    ax.set_axis_off()
    ax.text(.45, 7.99, "Does partner similarity help recover nonadditive responses?",
            fontsize=21.5, color=ink, weight="bold")
    ax.text(.47, 7.59, "Average precision (AP) across gene–pair responses, higher is better. Compare methods within each column because the positive labels differ.",
            fontsize=12, color=muted)
    ax.text(.47, 6.76, "Ranking method", fontsize=14, color=ink, weight="bold")
    ax.text(2.72, 6.76, "Information used", fontsize=14, color=ink, weight="bold")
    ax.text(.47, 6.40, "Gray bars show reference methods. Colored bars show", fontsize=11, color=muted)
    ax.text(.47, 6.15, "successive additions to the same classifier.", fontsize=11, color=muted)
    ax.plot([.49, .88], [5.85, 5.85], color=ink, lw=1.3, ls=(0, (3, 2)))
    ax.text(.97, 5.85, "Fraction of responses labeled positive", fontsize=10.8, color=muted, va="center")

    y = np.array([5.31, 4.91, 4.51, 4.11, 3.55, 3.15, 2.75, 2.35])
    ax.add_patch(Rectangle((.39, 2.15), 14.42, .40, fc="#EAF3F4", lw=0))
    for h in [5.59, 3.83, 2.04]:
        ax.plot([.39, 14.81], [h, h], color=rule, lw=1.1)
    for i, (label, detail) in enumerate(methods.values()):
        ax.text(.47, y[i], label, fontsize=11.7, weight="bold" if i in (3, 7) else "normal",
                color=ink, va="center")
        ax.text(2.72, y[i], detail, fontsize=11, color=muted, va="center")
    ax.text(.47, 1.71, "Partner weighting minus gene-wise ridge", fontsize=11.4,
            weight="bold", color=ink, va="center")
    ax.text(.47, 1.32, "Partner weighting minus equal weights", fontsize=11.4,
            weight="bold", color=ink, va="center")

    ceiling = max(scores.to_numpy().max(), rates.to_numpy().max())
    for j, (endpoint, (study, criterion, rule_text, color)) in enumerate(endpoints.items()):
        left = 5.66 + 3.11*j
        right = left + 2.86
        values = scores[endpoint]
        prevalence = rates.loc["partner", endpoint]
        ax.plot([left, right], [7.29, 7.29], color=color, lw=2.6)
        ax.text(left, 6.99, study, fontsize=11.8, weight="bold", color=color)
        ax.text(left, 6.64, criterion, fontsize=12.5, weight="bold", color=ink)
        ax.text(left, 6.30, rule_text, fontsize=10.3, color=muted)
        ax.text(left, 5.85, f"{prevalence:.2%} positive", fontsize=11.3, color=color, weight="bold", va="center")
        for i, value in enumerate(values):
            bar = color if i >= 4 else "#8297A5"
            ax.add_patch(Rectangle((left, y[i]-.088), 1.96, .176, fc="#EDF1F4", lw=0))
            ax.add_patch(Rectangle((left, y[i]-.088), 1.96*value/ceiling, .176, fc=bar, lw=0))
            ax.text(right, y[i], f"{value:.2%}", color=ink, ha="right", va="center", fontsize=11.7,
                    weight="bold" if value == values.max() or i == 7 else "normal")
        ref = left + 1.96*prevalence/ceiling
        ax.plot([ref, ref], [2.18, 5.51], color=ink, lw=1.15, ls=(0, (2.5, 2.5)))
        for h, baseline in [(1.71, "ridge"), (1.32, "unweighted")]:
            diff = 100*(values.partner - values[baseline])
            ax.text((left+right)/2, h, f"{diff:+.2f} pp", color=color, fontsize=12.5,
                    ha="center", va="center", weight="bold")

    ax.plot([.39, 14.81], [.98, .98], color=rule, lw=1.1)
    ax.text(.47, .62, "Positive differences in percentage points (pp) favor partner weighting. All bars start at zero and use the same scale.",
            fontsize=11.1, color=ink)
    ax.text(.47, .28, "Norman uses five overlapping splits. Both Wessels columns score the same 86 pairs, using different evidence from their two array orientations.",
            fontsize=10.8, color=muted)
    return fig
