"""Plot full-budget prediction errors and uncertainty contributions for seven Norman RNA programs."""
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
    "mcm_prereplication_complex": "Replication origin licensing",
    "cellcycle_S": "S phase",
    "cellcycle_G2M": "G2/M phase",
    "dna_replication_fork": "DNA replication machinery",
    "homologous_recombination_fanconi": "DNA repair (HR/Fanconi)",
    "chromosome_condensation_cohesion": "Condensin and cohesin",
    "kinetochore_spindle_checkpoint": "Kinetochore and spindle checkpoint",
}


def plot_cycle_recovery(curves_path, influence_path, output_dir):
    """Compare three predictors and show additive contributions to the mean and variance of the group margin."""
    curves = pd.read_csv(curves_path, dtype={"budget": str})
    influences = pd.read_csv(influence_path, dtype={"budget": str})
    score = curves.loc[curves.assay.eq("original") & curves.budget.eq("full")].set_index(
        "panel_id", verify_integrity=True)
    influence = influences.loc[influences.assay.eq("original") & influences.budget.eq("full")].set_index(
        "panel_id", verify_integrity=True)
    if set(score.index) != set(PROGRAMS) or set(influence.index) != set(PROGRAMS):
        raise ValueError("Expected scores and uncertainty contributions for all seven registered programs.")

    values = score[["adapted_mae", "local_mae", "addition_mae"]].join(
        influence[["mean_contribution", "variance_share_pct"]]).sort_values(
            "variance_share_pct", ascending=False, kind="stable")
    if not np.isfinite(values).all().all():
        raise ValueError("All plotted values must be finite.")
    np.testing.assert_allclose(values.mean_contribution.sum(), influence.group_margin, atol=1e-9)
    np.testing.assert_allclose(values.variance_share_pct.sum(), 100, atol=1e-6)
    np.testing.assert_allclose(influence.mean_contribution, influence.program_margin / len(PROGRAMS), atol=1e-9)

    ink, muted = "#242C32", "#51616A"
    error_scale = LinearSegmentedColormap.from_list("error", ["#F2F7F8", "#A7CCD5", "#367F95", "#165065"])
    margin_scale = LinearSegmentedColormap.from_list("margin", ["#A14747", "#F7F5F0", "#23756B"])
    variance_scale = LinearSegmentedColormap.from_list("variance", ["#F8F0DE", "#E6B768", "#A6642E"])
    heat = values.to_numpy()
    error_norm = Normalize(heat[:, :3].min(), heat[:, :3].max())
    extent = max(abs(heat[:, 3]).max(), 1e-8)
    margin_norm = Normalize(-extent, extent)
    var_norm = Normalize(min(0., heat[:, 4].min()), max(heat[:, 4].max(), 1.))
    scales = [(error_scale, error_norm)] * 3 + [(margin_scale, margin_norm), (variance_scale, var_norm)]
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    full_min, full_max = score.n_local_min.unique().item(), score.n_local_max.unique().item()
    style = {"font.family": "DejaVu Sans", "text.color": ink, "svg.fonttype": "none",
             "svg.hashsalt": "cdse-norman-seven-cycle"}

    with plt.rc_context(style):
        fig = plt.figure(figsize=(10.7, 5.65))
        fig.text(.041, .954, "Cell cycle and DNA repair in Norman", va="top", fontsize=18, weight="semibold")
        fig.text(.041, .879, f"Wessels → Norman   ·   Glycolysis + G1/S measured   ·   {full_min}–{full_max} local training pairs",
                 va="top", color=muted, fontsize=10.7)
        grid = fig.add_gridspec(1, 3, left=.041, right=.966, top=.709, bottom=.14,
                                width_ratios=(2.63, 2.53, 2.09), wspace=.10)
        names, scores, contributions = [fig.add_subplot(grid[0, j]) for j in range(3)]
        for ax, width in [(names, 1), (scores, 3), (contributions, 2)]:
            ax.set(xlim=(0, width), ylim=(len(values), 0))
            ax.axis("off")
        names.text(0, 1.027, "Hidden RNA program", transform=names.transAxes, fontsize=9.6, color=muted)
        for i, panel in enumerate(values.index):
            names.text(0, i+.5, PROGRAMS[panel], va="center", fontsize=10.3)

        for ax, title, headers, cols in [
                (scores, "Standardized mean absolute error", ("Adapted", "Local only", "Raw addition"), (0, 1, 2)),
                (contributions, "Contribution to group recovery", ("Mean margin", "Variance share"), (3, 4))]:
            ax.text(.5, 1.16, title, transform=ax.transAxes, ha="center", fontsize=11.0, weight="semibold")
            ax.plot([0, 1], [1.12, 1.12], transform=ax.transAxes, color="#C3CCCC", lw=.75, clip_on=False)
            for j, (header, col) in enumerate(zip(headers, cols)):
                ax.text((j+.5)/len(cols), 1.027, header, transform=ax.transAxes, ha="center",
                        color=muted, fontsize=9.3)
                cmap, norm = scales[col]
                for i, value in enumerate(heat[:, col]):
                    color = cmap(norm(value))
                    luminance = np.dot(color[:3], [.2126, .7152, .0722])
                    ax.add_patch(Rectangle((j, i), 1, 1, facecolor=color, edgecolor="white", lw=1.45))
                    if col < 3:
                        label = f"{value:.3f}"
                    elif col == 3:
                        label = f"{value:+.4f}".replace("-", "−")
                    else:
                        label = f"{value:.1f}%".replace("-", "−")
                    ax.text(j+.5, i+.5, label, ha="center", va="center", fontsize=11,
                            color="white" if luminance < .52 else ink, weight="semibold")
        fig.text(.041, .083, "Mean-margin terms sum to the group target minus adapted error. Each program has weight 1/7.",
                 color=muted, fontsize=8.8)
        fig.text(.041, .043, "Variance shares sum to 100% and include covariance among programs under resampling of held-out pairs.",
                 color=muted, fontsize=8.8)
        for ext in ("png", "svg"):
            fig.savefig(output / f"norman-cycle-recovery.{ext}", dpi=300,
                        metadata={"Date": None} if ext == "svg" else None, facecolor="white")
        plt.close(fig)


if __name__ == "__main__":
    base = Path("results/cycle_adaptation")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--curves", type=Path, default=base / "program-curves.csv")
    cli.add_argument("--influence", type=Path, default=base / "program-influence.csv")
    cli.add_argument("--output-dir", type=Path, default=base / "figures")
    args = cli.parse_args()
    plot_cycle_recovery(args.curves, args.influence, args.output_dir)
