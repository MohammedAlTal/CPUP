import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import Rectangle


def plot_shared_repeatability(table, directory):
    """Draw one directly labeled readout per reviewed program, ordered by Wessels repeatability."""
    ranked = table.sort_values("wessels_median_half_rho", ascending=False, na_position="last")
    colors = LinearSegmentedColormap.from_list("repeatability", ["#b5492c", "#fbf8ef", "#83b5ac", "#004b49"])
    scale = TwoSlopeNorm(vmin=-1, vcenter=0, vmax=1)
    with mpl.rc_context({"font.family": "DejaVu Sans", "svg.fonttype": "none", "svg.hashsalt": "shared-manual"}):
        fig, axes = plt.subplots(1, 2, figsize=(14.7, 9.4))
        fig.subplots_adjust(left=.035, right=.98, top=.806, bottom=.12, wspace=.08)
        fig.text(.035, .947, "Which single-target program rankings repeat?", size=23, weight="bold", color="#173536")
        fig.text(.035, .899, "Median Spearman correlation between rankings from two disjoint halves of the cells, over ten splits.", size=13)
        fig.text(.035, .863, "Norman  ·  105 activation targets       Wessels  ·  26 knockdown targets", size=11, color="#436666")
        for ax, section in zip(axes, (ranked.iloc[:20], ranked.iloc[20:])):
            ax.set_xlim(0, 1)
            ax.set_ylim(20.5, -.55)
            ax.axis("off")
            for x, title in [(.005, "Program"), (.77, "Norman"), (.92, "Wessels")]:
                ax.text(x, -.26, title, ha="left" if x == .005 else "center", size=10.3, weight="bold", color="#294548")
            for j, row in enumerate(section.itertuples(), start=1):
                y = j - .15
                label = row.readout.removesuffix(" transcripts")
                ax.text(.005, y, label, va="center", size=9.8, color="#273637")
                for x, value in [(.70, row.norman_median_half_rho), (.85, row.wessels_median_half_rho)]:
                    face = "#e9e9e4" if np.isnan(value) else colors(scale(value))
                    ax.add_patch(Rectangle((x, y-.407), .139, .814, facecolor=face, edgecolor="none"))
                    ax.text(x+.0695, y, "—" if np.isnan(value) else f"{value:.2f}".replace("-", "−"),
                            va="center", ha="center", fontsize=10,
                            color="white" if np.isfinite(value) and value > .69 else "#162e30")
        fig.text(.035, .079, "At 1, both halves ranked every target in the same order. Negative values indicate opposite rank tendencies.", size=10.5)
        fig.text(.035, .047, "—  TGF-β / SMAD retained three shared markers and requires four. Each column uses its own screen’s targets and S controls.", size=10.5, color="#425252")
        for suffix in ["png", "svg"]:
            destination = directory / f"single-target-repeatability.{suffix}"
            fig.savefig(destination, dpi=165, metadata={"Date": None} if suffix == "svg" else None)
        plt.close(fig)
