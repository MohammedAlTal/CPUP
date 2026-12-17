from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.colors import LogNorm, LinearSegmentedColormap
from matplotlib.patches import Rectangle


def plot_condition_support(conditions: pd.DataFrame, output: Path) -> None:
    """Show the number of metadata rows assigned to each single and double factor combination."""
    counts = conditions.groupby("target_key").cells.sum().to_dict()
    factors = sorted({name for key in counts if key for name in key.split("|")}, key=lambda x: x.split("-", 1)[-1])
    labels = [key.split("-", 1)[-1] for key in factors]
    if len(set(labels)) != len(labels):
        labels = factors
    n = len(factors)
    max_count = max(int(v) for key, v in counts.items() if key and len(key.split("|")) <= 2)
    palette = LinearSegmentedColormap.from_list("joung_design", ["#fff0c9", "#eeb87d", "#cf734b", "#893d3b", "#4f2e41"])
    norm = LogNorm(vmin=1, vmax=max(max_count, 2))
    with mpl.rc_context({"font.family": "DejaVu Sans", "svg.fonttype": "none", "svg.hashsalt": "GSE217066"}):
        fig, ax = plt.subplots(figsize=(9.2, 7.8))
        for i, row in enumerate(factors):
            for j, col in enumerate(factors[:i+1]):
                key = row if i == j else "|".join(sorted((row, col)))
                count = int(counts.get(key, 0))
                fill = palette(norm(count)) if count else "#eef0f1"
                ax.add_patch(Rectangle((j-0.49, i-0.49), .98, .98, facecolor=fill,
                                       edgecolor="#3d3c40" if i == j else "white",
                                       linewidth=1.35 if i == j else .8))
                light = count and norm(count) > .58
                ax.text(j, i, f"{count:,}" if count else "—", ha="center", va="center",
                        fontsize=7.3, color="white" if light else "#322c30", weight="bold" if i == j else "normal")
        ax.set(xlim=(-.52,n-.48), ylim=(n-.48,-.52), aspect="equal")
        ax.set_xticks(range(n), labels, rotation=45, ha="right")
        ax.set_yticks(range(n), labels)
        ax.tick_params(length=0, labelsize=9)
        for spine in ax.spines.values():
            spine.set_visible(False)
        fig.subplots_adjust(left=.12,right=.97,bottom=.16,top=.84)
        fig.text(.075,.95,"Joung single and double conditions",fontsize=19,fontweight="bold",color="#362d34")
        fig.text(.075,.905,"Outlined diagonal shows singles. Each other tile counts cells assigned to that pair.",fontsize=10,color="#49434a")
        fig.text(.075,.041,"Darker shading indicates more cells (log scale). A dash marks an absent combination.",fontsize=9.5,color="#49434a")
        for ext in ("png","svg"):
            fig.savefig(output / f"condition-support.{ext}", dpi=170, bbox_inches="tight", pad_inches=.18,
                        metadata={"Date": None} if ext == "svg" else {})
        plt.close(fig)
