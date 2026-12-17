"""Display the eight Wessels reference-split correlations supporting or weakening each Norman link."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Patch, Rectangle
from matplotlib.transforms import blended_transform_factory
import numpy as np
import pandas as pd

from .network_layout import network_layout


def plot_link_evidence(correlations, comparison, output_dir):
    """Group the eight crossed correlations by first program, retaining a row for every reference link."""
    keys = ["program_a", "program_b"]
    records = pd.read_csv(correlations).query("design == 'wessels' and seed == 4500").copy()
    summary = pd.read_csv(comparison)
    names = network_layout().set_index("program_id").label.str.replace("\n", " ", regex=False)
    names = names.replace({"Mitochondrial ribosome": "Mito. ribosome",
                           "Serine / glycine / one-carbon": "Ser/Gly/one-carbon",
                           "Pyrimidine / dNTP synthesis": "Pyrimidine/dNTP"})
    summary["first_label"] = summary.program_a.map(names)
    summary = summary.sort_values(["first_label", "wessels_min_aligned_rho", "program_b"],
                                  ascending=[True, False, True]).set_index(keys)
    readouts = ["log_on_log_residual", "linear_on_log_residual", "log_on_cpm_residual", "linear_on_cpm_residual"]
    orientation = records.norman_sign.map({"positive": 1, "negative": -1})
    records[["rho_ab", "rho_ba"]] = records[["rho_ab", "rho_ba"]].mul(orientation, axis=0)
    pivot = records.pivot(index=keys, columns="readout", values=["rho_ab", "rho_ba"]).swaplevel(axis=1)
    matrix = pivot.reindex(index=summary.index, columns=pd.MultiIndex.from_product([readouts, ["rho_ab", "rho_ba"]]))
    values = matrix.to_numpy()
    if (len(summary) != 29 or not summary.index.is_unique or len(records) != 29*4
            or not records.n_pairs.eq(136).all() or not np.isfinite(values).all()
            or not np.allclose(values.min(axis=1), summary.wessels_min_aligned_rho, rtol=0, atol=1e-12)):
        raise ValueError("Expected the eight signed correlations for all 29 links on 136 reference-split pairs.")
    palette = LinearSegmentedColormap.from_list("aligned-rho", ["#296F8F", "#F8F7F2", "#B9612C"])
    bound = max(.4, np.ceil(10*np.abs(values).max())/10)
    output_dir.mkdir(parents=True, exist_ok=True)
    rc = {"font.family": "DejaVu Sans", "text.color": "#24313A", "svg.fonttype": "none",
          "svg.hashsalt": "knockdown-link-evidence"}
    with plt.rc_context(rc):
        fig = plt.figure(figsize=(6.85, 7.5))
        ax = fig.add_axes([.494, .095, .483, .792])
        m = ax.pcolormesh(values, cmap=palette, norm=Normalize(-bound, bound),
                          edgecolors="white", linewidth=.45, antialiased=False)
        ax.set(xlim=(0, 8), ylim=(len(matrix), 0))
        ax.set_yticks([])
        ax.set_xticks(np.arange(8)+.5, ["A/B", "B/A"]*4, fontsize=8.1)
        ax.xaxis.tick_top()
        ax.tick_params(length=0, pad=4)
        ax.spines[:].set_visible(False)
        text_trans = blended_transform_factory(fig.transFigure, ax.transData)
        # Label each first program once; horizontal separators delimit its partner rows.
        for name, block in summary.reset_index().groupby("program_a", sort=False):
            indices = block.index.to_numpy()
            start = indices.min()
            ax.text(.018, indices.mean()+.5, names[name], transform=text_trans, clip_on=False,
                    ha="left", va="center", fontsize=8.15, weight="medium")
            if start:
                ax.plot([.018, .977], [start, start], transform=text_trans, clip_on=False,
                        color="#8D989C", alpha=.7, lw=.55, solid_capstyle="butt", zorder=4)
        for idx, (_, program) in enumerate(matrix.index):
            ax.text(.249, idx+.5, names[program], transform=text_trans, clip_on=False,
                    ha="left", va="center", fontsize=8.05)
        for x, label in [(.018, "Program"), (.249, "Partner")]:
            fig.text(x, .900, label, fontsize=8.45, weight="semibold")
        for column in [2, 4, 6]:
            ax.axvline(column, lw=2.8 if column == 4 else 1.5, color="white")
        for y, x in zip(*np.where(values >= .35)):
            ax.add_patch(Rectangle((x+.045, y+.08), .91, .84, ec="#34424B", lw=1.05, fill=False))
        trans = ax.get_xaxis_transform()
        for x, name in [(1, "Log₂"), (3, "Linear"), (5, "Log₂"), (7, "Linear")]:
            ax.text(x, 1.039, name, transform=trans, ha="center", va="bottom", fontsize=9.2)
        for x, name in [(2, "Log₂ RNA"), (6, "CPM")]:
            ax.text(x, 1.080, name, transform=trans, ha="center", va="bottom", fontsize=10.3, weight="semibold")
            ax.plot([x-1.92, x+1.92], [1.071, 1.071], transform=trans, color="#8D9A9E", lw=.6, clip_on=False)
        colorbar_ax = fig.add_axes([.495, .048, .270, .013])
        bar = fig.colorbar(m, cax=colorbar_ax, orientation="horizontal", ticks=[-bound, 0, bound])
        bar.outline.set_visible(False)
        bar.ax.tick_params(length=2.7, labelsize=8.2, color="#8D9A9E")
        bar.set_label("Sign-aligned ρ", fontsize=8.15, labelpad=1)
        fig.legend([Patch(facecolor="none", edgecolor="#34424B", lw=1.05)], ["≥ 0.35"],
                   loc="center right", bbox_to_anchor=(.982, .053), frameon=False,
                   handlelength=1.0, handletextpad=.5, fontsize=8.15)
        fig.savefig(output_dir / "link-evidence-heatmap.png", dpi=220, metadata={"Software": "Matplotlib"})
        fig.savefig(output_dir / "link-evidence-heatmap.svg", metadata={"Date": None})
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--correlations", type=Path, default=Path("results/knockdown_replication/link-correlations.csv.gz"))
    parser.add_argument("--comparison", type=Path, default=Path("results/knockdown_replication/link-comparison.csv"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/knockdown_replication/figures"))
    args = parser.parse_args()
    plot_link_evidence(args.correlations, args.comparison, args.output_dir)
