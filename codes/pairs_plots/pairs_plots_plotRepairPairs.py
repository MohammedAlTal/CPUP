"""Show which Norman doubles contribute most to repair and replication uncertainty."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


PROGRAMS = {
    "homologous_recombination_fanconi": "HR/Fanconi",
    "dna_replication_fork": "Replication fork",
}


def plot_repair_pairs(influence_path, output_dir):
    """Plot top pair shares and signed fold-centered margins on separate, common program scales."""
    table = pd.read_csv(influence_path, dtype={"budget": str})
    subset = table.loc[table.assay.eq("original") & table.budget.eq("full") & table.panel_id.isin(PROGRAMS)]
    if subset.pair_id.nunique() != 104 or len(subset) != 104 * len(PROGRAMS):
        raise ValueError("Expected one full-budget entry for each of 104 pairs and each of the two programs.")

    programs = list(PROGRAMS)
    shares = subset.pivot(index="pair_id", columns="panel_id", values="variance_share_pct")[programs]
    centered = subset.pivot(index="pair_id", columns="panel_id", values="fold_centered_margin")[programs]
    if not np.isfinite(shares).all().all() or not np.isfinite(centered).all().all() or (shares < 0).any().any():
        raise ValueError("Expected finite signed margins and nonnegative uncertainty shares.")
    np.testing.assert_allclose(shares.sum(axis=0), 100, rtol=1e-7)
    ranks = shares.rank(ascending=False, method="min")
    selected = ranks.min(axis=1).le(5)
    ordering = pd.DataFrame({"best_rank": ranks.min(axis=1), "max_share": shares.max(axis=1)}).loc[selected]
    order = ordering.reset_index().sort_values(["best_rank", "max_share", "pair_id"],
                                               ascending=[True, False, True]).pair_id
    shares, centered = shares.loc[order], centered.loc[order]

    ink, muted = "#1e2a33", "#485864"
    share_cmap = LinearSegmentedColormap.from_list("pair_variance", ["#f5f3fa", "#cec7e0", "#9680b9", "#553268"])
    margin_cmap = LinearSegmentedColormap.from_list("pair_margin", ["#a24225", "#f5e4cf", "#fbf9f4", "#c0e2dc", "#00746d"])
    share_norm = Normalize(0, max(1., shares.to_numpy().max()))
    limit = max(1e-9, abs(centered.to_numpy()).max())
    margin_norm = Normalize(-limit, limit)
    row_count = len(order)
    height = 2.35 + 0.41 * row_count
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)

    heights = {"top": (height - 1.53) / height, "bottom": 0.77 / height}
    style = {"font.family": "DejaVu Sans", "text.color": ink, "svg.fonttype": "none",
             "svg.hashsalt": "norman-repair-pair-uncertainty"}
    with plt.rc_context(style):
        fig = plt.figure(figsize=(9.7, height))
        fig.text(.041, 1-.20/height, "Which Norman pairs contribute the most uncertainty?",
                 va="top", fontsize=17.3, weight="semibold")
        fig.text(.041, 1-.57/height, "Wessels → Norman    ·    Glycolysis + G1/S measured    ·    83–84 local training pairs",
                 va="top", fontsize=10.6, color=muted)
        grid = fig.add_gridspec(1, 3, left=.041, right=.964, top=heights["top"], bottom=heights["bottom"],
                                width_ratios=(2.52, 2.42, 2.42), wspace=.12)
        names, variance, direction = [fig.add_subplot(grid[0, j]) for j in range(3)]
        for ax, width in ((names, 1), (variance, 2), (direction, 2)):
            ax.set(xlim=(0, width), ylim=(row_count, 0))
            ax.axis("off")
        heading_y = -.31
        names.text(0, heading_y, "Held-out gene pair", color=muted, fontsize=9.4, va="center")
        for i, pair_id in enumerate(order):
            names.text(0, i+.5, pair_id.replace("+", " + "), va="center", fontsize=10.4)
        for ax, title, values, cmap, norm, fmt in [
                (variance, "Share of program variance", shares, share_cmap, share_norm, "percent"),
                (direction, "Margin relative to fold mean", centered, margin_cmap, margin_norm, "signed")]:
            ax.text(1, -.98, title, va="center", ha="center", fontsize=11.5, weight="semibold", clip_on=False)
            ax.plot([0, 2], [-.68, -.68], lw=.75, color="#d1cfd3", clip_on=False)
            for j, program in enumerate(programs):
                ax.text(j+.5, heading_y, PROGRAMS[program], va="center", ha="center", color=muted, fontsize=9.3)
                for i, value in enumerate(values[program]):
                    color = cmap(norm(value))
                    luminance = np.dot(color[:3], [.2126, .7152, .0722])
                    ax.add_patch(Rectangle((j, i), 1, 1, facecolor=color, edgecolor="white", lw=1.6))
                    if fmt == "percent":
                        label = "<0.1%" if 0 < value < .05 else f"{value:.1f}%"
                    else:
                        label = f"{value:+.3f}".replace("-", "−")
                    ax.text(j+.5, i+.5, label, ha="center", va="center", size=11,
                            color="white" if luminance < .5 else ink, weight="semibold")

        fig.text(.041, .45/height, "Rows include the five largest variance contributors to either program among 104 pairs.",
                 color=muted, fontsize=8.7)
        fig.text(.041, .17/height, "Margins are in standardized error units. Positive values indicate more favorable recovery than the fold average.",
                 color=muted, fontsize=8.7)
        for ext in ("png", "svg"):
            fig.savefig(out / f"norman-repair-pairs.{ext}", dpi=300, facecolor="white",
                        metadata={"Date": None} if ext == "svg" else None)
        plt.close(fig)


if __name__ == "__main__":
    base = Path("results/repair_pair_influence")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--influence", type=Path, default=base / "pair-influence.csv")
    cli.add_argument("--output-dir", type=Path, default=base / "figures")
    args = cli.parse_args()
    plot_repair_pairs(args.influence, args.output_dir)
