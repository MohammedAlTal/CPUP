"""Compare the CPUP and published forecasts on the two Norman benchmark evaluations."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def plot_program_benchmark(root, destination):
    """Draw one labeled vertical bar chart for each benchmark's own outcome and metric."""
    stats = Path(root) / "stats"
    ranking = pd.read_csv(stats / "bench_score/bench_score_programRanking.csv")
    program_scores = ranking[ranking.coverage_scope.eq("complete_markers")].set_index("method")
    gene_scores = pd.read_csv(stats / "bench_sherl/bench_sherl_scores.csv").set_index("method")
    runs = pd.read_csv(stats / "bench_sherl/bench_sherl_reportedRuns.csv")
    published = runs[runs.source.eq("manuscript")]
    if published.run.nunique() != 5 or len(published) != 5:
        raise ValueError("Expected five published SHERLOCK runs.")
    np.testing.assert_allclose(gene_scores.at["sherlock", "pooled_pearson"], published.pooled_pearson.mean())
    if program_scores.index.has_duplicates or gene_scores.index.has_duplicates:
        raise ValueError("A benchmark must contain one summary score per method.")
    if not program_scores.n_programs.eq(32).all() or not program_scores.n_splits.eq(5).all():
        raise ValueError("Expected a complete 32-program comparison across five splits.")
    public_learned = program_scores.drop(index=["cpup_ridge", "cpup_calibrated_sum", "additive_model", "no_change"])
    best_public = public_learned.standardized_mae.idxmin()

    cpup, addition, external = "#276775", "#949CA4", "#B3653F"
    panels = [
        {
            "title": "Ahlmann-Eltze benchmark", "detail": "32 cell programs  ·  5 splits",
            "metric": "Scaled mean absolute error\n(lower is better)", "step": .1, "limit": .62,
            "scores": program_scores.loc[["cpup_ridge", "cpup_calibrated_sum", "additive_model", best_public], "standardized_mae"],
            "names": ["Our model\n(program ridge)", "Our calibrated\nsum", "Addition", public_learned.at[best_public, "label"]],
            "colors": [cpup, cpup, addition, external],
        },
        {
            "title": "SHERLOCK benchmark", "detail": "3,270 genes  ·  22 held-out pairs",
            "metric": "Pooled Pearson r\n(higher is better)", "step": .2, "limit": 1.0,
            "scores": gene_scores.loc[["cdse_ridge", "additive_model", "sherlock"], "pooled_pearson"],
            "names": ["Our model\n(gene-wise ridge)", "Addition", "SHERLOCK\n(5-run mean)"],
            "colors": [cpup, addition, external],
        },
    ]
    plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none", "svg.hashsalt": "cpup-benchmark-bars"})
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.40), gridspec_kw={"width_ratios": [4.1, 3.35]})
    fig.subplots_adjust(left=.085, right=.985, bottom=.18, top=.78, wspace=.30)
    for axis, panel in zip(axes, panels):
        positions = np.arange(len(panel["names"]))
        scores = panel["scores"].to_numpy()
        if not np.isfinite(scores).all() or not ((scores >= 0) & (scores < panel["limit"])).all():
            raise ValueError(f"Unexpected score outside the plotted range in {panel['title']}.")
        axis.bar(positions, scores, width=.58, color=panel["colors"], edgecolor="none", zorder=2)
        for x, score in zip(positions, scores):
            axis.annotate(f"{score:.4f}", (x, score), xytext=(0, 4), textcoords="offset points",
                          ha="center", va="bottom", fontsize=10, weight="bold", color="#24313A", zorder=3)
        axis.set_title(panel["title"], fontsize=14, weight="bold", pad=27, color="#202D36")
        axis.text(.5, 1.052, panel["detail"], ha="center", va="center", transform=axis.transAxes,
                  fontsize=9.5, color="#465561")
        axis.set_ylabel(panel["metric"], fontsize=9.5, color="#26343D")
        axis.set_ylim(0, panel["limit"])
        axis.set_yticks(np.arange(0, panel["limit"] + 1e-6, panel["step"]))
        axis.set_xlim(-.50, len(positions) - .50)
        axis.set_xticks(positions, panel["names"], fontsize=9)
        axis.tick_params(axis="y", labelsize=8, colors="#44545C", length=0, pad=4)
        axis.tick_params(axis="x", length=0, pad=7, colors="#26343D")
        axis.grid(axis="y", color="#E0E5E8", linewidth=.65, zorder=0)
        axis.spines[["top", "right", "left"]].set_visible(False)
        axis.spines["bottom"].set_color("#63737C")
        axis.spines["bottom"].set_linewidth(.9)
    destination = Path(destination)
    destination.mkdir(parents=True, exist_ok=True)
    fig.savefig(destination / "study_paper_programBenchmarks.png", dpi=300, facecolor="white")
    svg = destination / "study_paper_programBenchmarks.svg"
    fig.savefig(svg, facecolor="white", metadata={"Date": None})
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2],
                        help="CPUP checkout containing the released benchmark tables")
    parser.add_argument("--output", type=Path, help="Defaults to paper/study_paper in the checkout")
    args = parser.parse_args()
    plot_program_benchmark(args.root, args.output or args.root / "paper/study_paper")
