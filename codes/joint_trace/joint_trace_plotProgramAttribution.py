"""Rank Norman program gains and show their sensitivity to each omitted target."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, PercentFormatter
import numpy as np
import pandas as pd


PROGRAM_LABELS = {
    "dna_replication_fork": "DNA replication fork",
    "homologous_recombination_fanconi": "HR/Fanconi repair",
    "kinetochore_spindle_checkpoint": "Kinetochore & spindle checkpoint",
    "serine_glycine_one_carbon": "Serine, glycine & one-carbon",
    "pyrimidine_dntp_synthesis": "Pyrimidine & dNTP synthesis",
    "cytosolic_ribosomal_proteins": "Cytosolic ribosomal proteins",
    "aminoacyl_trna_synthetases": "tRNA charging enzymes",
    "mcm_prereplication_complex": "Replication origin licensing (MCM)",
    "spliceosome_core": "Spliceosome core",
    "glycolytic_enzymes": "Glycolytic enzymes",
    "oxphos_complex_I": "Complex I subunits",
    "proteasome_core": "Proteasome subunits",
}


def plot_program_attribution(root, results_dir, output_dir):
    """Show each full-pair gain and its omission range, then count the overall gains after target removal."""
    results_dir, output_dir = Path(results_dir), Path(output_dir)
    programs = pd.read_csv(results_dir / "program-gains.csv").sort_values("rank")
    targets = pd.read_csv(results_dir / "target-omissions.csv").sort_values(["advantage_pct", "omitted_target"])
    full = pd.read_csv(results_dir / "overall.csv")
    registry = pd.read_csv(Path(root) / "results/shared_panel_freeze/endpoints.csv").query("role == 'primary'").set_index("program_id")
    if (len(programs) != 32 or not programs.program.is_unique or set(programs.program) != set(registry.index)
            or not targets.omitted_target.is_unique or targets.empty or len(full) != 1
            or not np.isfinite(targets.advantage_pct).all()):
        raise ValueError("Expected 32 frozen programs, unique target omissions and one overall comparison.")
    names = registry.endpoint_label.str.removesuffix(" transcripts").to_dict()
    names.update(PROGRAM_LABELS)
    programs = programs.assign(label=programs.program.map(names))
    if programs.label.duplicated().any():
        raise ValueError("Program display names must be unique.")
    columns = ["advantage", "min_omission_advantage", "max_omission_advantage", "p_maxT"]
    if not np.isfinite(programs[columns]).all().all() or (programs[columns[1]] > programs[columns[2]]).any():
        raise ValueError("Incomplete program gains, omission ranges or adjusted probabilities.")
    lo = min(0., programs[columns[:3]].min().min())
    hi = max(0., programs[columns[:3]].max().max())
    pad = max(hi-lo, .01) * .055
    output_dir.mkdir(parents=True, exist_ok=True)
    ink, grey, good, worse = "#292D2D", "#717677", "#2D7777", "#B6553D"
    style = {"font.family": "DejaVu Sans", "font.size": 10, "text.color": ink,
             "axes.labelcolor": ink, "xtick.color": "#4B5253", "ytick.color": ink,
             "svg.fonttype": "none", "svg.hashsalt": "norman-ridge-program-attribution"}
    with plt.rc_context(style):
        fig = plt.figure(figsize=(10.4, 8.0))
        fig.text(.032, .953, "Norman co-response ridge", fontsize=19, fontweight="semibold")
        fig.text(.032, .894, "A", fontsize=13, fontweight="bold", color=good)
        fig.text(.064, .894, "Error reduction by RNA program", fontsize=13, fontweight="semibold")
        for block in range(2):
            ax = fig.add_axes([.254 + .482*block, .419, .222, .437])
            subset = programs.iloc[block * 16:(block + 1) * 16]
            y = np.arange(len(subset))
            gains = subset.advantage.to_numpy()
            ax.barh(y, gains, height=.61, color=np.where(gains>=0, good, worse), alpha=.84, zorder=2)
            ax.hlines(y, subset.min_omission_advantage, subset.max_omission_advantage, lw=.95, color=ink, zorder=4)
            for endpoint in ("min_omission_advantage", "max_omission_advantage"):
                ax.vlines(subset[endpoint], y-.14, y+.14, lw=.95, color=ink, zorder=4)
            labels = [name + (" *" if p <= .05 else "") for name, p in zip(subset.label, subset.p_maxT)]
            ax.set_yticks(y, labels, fontsize=8.6)
            ax.set_ylim(15.55, -.62)
            ax.set_xlim(lo-pad, hi+pad)
            ax.xaxis.set_major_locator(MaxNLocator(nbins=4, steps=[1, 2, 4, 5, 10]))
            ax.axvline(0, color="#838887", lw=.75, zorder=1)
            ax.grid(axis="x", lw=.55, color="#E5E8E7")
            ax.set_axisbelow(True)
            ax.spines[:].set_visible(False)
            ax.tick_params(axis="both", length=0, pad=3)
            ax.tick_params(axis="x", labelsize=8.3)
        fig.text(.5, .362, "Error reduction vs. matched random (scaled MAE)", ha="center", fontsize=10)
        legend = [Line2D([], [], color=good, lw=7, alpha=.84, label=f"All {int(programs.n_pairs.iloc[0])} pairs"),
                  Line2D([], [], color=ink, lw=.95, marker="|", markersize=7,
                         label="Range after target omission")]
        fig.legend(handles=legend, ncols=2, frameon=False, loc="center left", bbox_to_anchor=(.46,.903),
                   columnspacing=1.3, handlelength=1.7, numpoints=2, fontsize=8.7)
        if programs.p_maxT.le(.05).any():
            fig.text(.837, .896, "* Adjusted P ≤ 0.05", fontsize=8.4)
        fig.text(.032, .291, "B", fontsize=13, fontweight="bold", color=good)
        fig.text(.064, .291, f"Overall gain after target omission · {len(targets)} targets", fontsize=13, fontweight="semibold")
        ax = fig.add_axes([.13, .104, .795, .139])
        gains = targets.advantage_pct.to_numpy()
        n_bins = min(25, max(10, int(np.ceil(np.sqrt(len(gains)) * 1.55))))
        counts, edges = np.histogram(gains, bins=n_bins)
        ax.bar(edges[:-1], counts, np.diff(edges)*.95, align="edge", color="#627D8A", alpha=.86, zorder=3)
        original = full.advantage_pct.iloc[0]
        ax.axvline(original, lw=1.15, ls=(0, (4, 3)), color=ink, zorder=4)
        ax.text(original, 1.03, f"All pairs  {original:.2f}%", transform=ax.get_xaxis_transform(),
                va="bottom", ha="center", color=ink, fontsize=9)
        lower = targets.iloc[0]
        upper = targets.iloc[-1]
        for extreme in (lower, upper):
            value = extreme.advantage_pct
            ax.annotate(f"{extreme.omitted_target}  {value:.2f}%", xy=(value, .01), xycoords=("data", "axes fraction"),
                        xytext=(value, .76), textcoords=("data","axes fraction"), ha="center", va="bottom",
                        arrowprops={"arrowstyle":"-", "color":grey, "lw":.8, "shrinkA":3, "shrinkB":2},
                        fontsize=9, fontweight="semibold", annotation_clip=False, zorder=5)
        span = max(np.ptp(gains), .01)
        ax.set_xlim(min(gains.min(),original)-.15*span, max(gains.max(),original)+.15*span)
        ax.set_ylim(0, max(1,counts.max()) * 1.12)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=3, integer=True))
        ax.xaxis.set_major_locator(MaxNLocator(nbins=9, steps=[1, 2, 5, 10]))
        ax.xaxis.set_major_formatter(PercentFormatter(xmax=100, decimals=1))
        ax.set_ylabel("Targets", fontsize=10, labelpad=4)
        ax.set_xlabel("Error reduction relative to matched random", fontsize=10, labelpad=7)
        ax.tick_params(axis="both", length=0, labelsize=8.6)
        ax.spines[:].set_visible(False)
        ax.spines["bottom"].set_visible(True)
        ax.spines["bottom"].set_color("#C5CACA")
        ax.grid(axis="y", lw=.55, color="#E5E8E7")
        ax.set_axisbelow(True)
        for extension in ("png", "svg"):
            fig.savefig(output_dir / f"norman-coresponse-attribution.{extension}", dpi=300, facecolor="white",
                        metadata={"Date": None} if extension == "svg" else None)
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path, default=Path("results/coresponse_attribution"))
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    plot_program_attribution(args.root, args.results_dir, args.output_dir or args.results_dir / "figures")
