from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter
import numpy as np
from sklearn.metrics import precision_recall_curve


def plot_event_recovery(predictions, metrics, output_dir):
    """Draw empirical precision–recall curves, event prevalence and fixed-budget operating points."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    colors = {"calibrated": "#546577", "ridge": "#B94E32", "partner": "#17694D"}
    names = {"calibrated": "Calibrated addition", "ridge": "Ridge", "partner": "Partner weighting"}
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 9.4, "pdf.fonttype": 42}):
        fig, axes = plt.subplots(1, 2, figsize=(8.05, 3.85), sharex=True, sharey=True)
        fig.subplots_adjust(left=.090, right=.976, top=.83, bottom=.27, wspace=.14)
        for ax, screen in zip(axes, ["Norman", "Wessels"]):
            data = predictions.loc[predictions.screen.eq(screen)]
            values = metrics.loc[metrics.screen.eq(screen)].set_index("model")
            truth = data.event_direction.ne(0)
            prevalence = truth.mean()
            ax.axhline(prevalence, color="#78706B", ls=(0, (3, 3)), lw=1.3)
            for model, color in colors.items():
                precision, recall, _ = precision_recall_curve(truth, data[model + "_score"])
                ax.step(recall[:-1], precision[:-1], where="post", lw=1.25, color=color)
                ax.scatter(values.loc[model, "recall"], values.loc[model, "precision"], s=35,
                           color=color, marker="D", edgecolor="white", linewidth=.7, zorder=5)
            ax.text(.975, prevalence - .012, f"Prevalence {prevalence:.1%}", color="#625C55", ha="right",
                    va="top", transform=ax.get_yaxis_transform(), fontsize=8.7)
            ax.set_title(f"{screen}  ·  {data.pair_id.nunique()} pairs", loc="left", weight="semibold", fontsize=12)
            ax.set(xlim=(0, 1.01), ylim=(0, 1.02), xlabel="Recall")
            ax.set_xticks(np.linspace(0, 1, 6))
            ax.set_yticks(np.linspace(0, 1, 6))
            ax.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
            ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
            ax.grid(axis="y", color="#E8E6E2", lw=.65)
            ax.spines[["top", "right"]].set_visible(False)
            ax.spines[["left", "bottom"]].set_color("#BBB9B4")
            ax.tick_params(length=0, pad=4)
        axes[0].set_ylabel("Precision")
        legend = [Line2D([0], [0], color=color, lw=2, label=names[key]) for key, color in colors.items()]
        legend.append(Line2D([0], [0], marker="D", linestyle="none", color="#444", markersize=5,
                             label="Top 10% per fold"))
        fig.legend(handles=legend, loc="lower center", ncol=4, frameon=False, handlelength=1.5,
                   columnspacing=1.55, bbox_to_anchor=(.5, .005))
        for extension in ("png", "pdf"):
            metadata = {"CreationDate": None, "ModDate": None} if extension == "pdf" else None
            fig.savefig(output_dir / f"program-event-recovery.{extension}", dpi=300, metadata=metadata)
        plt.close(fig)
