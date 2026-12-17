"""Plot ATP synthase marker names and measured detection across the two control pools."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import pandas as pd


def main() -> None:
    """Align old and current marker names with control detection in each screen."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--freeze-dir", type=Path, default=Path("results/shared_panel_freeze"))
    args = parser.parse_args()
    audit = pd.read_csv(args.freeze_dir / "alias-audit.csv")
    atp = audit.loc[audit.complex_v_subunit].sort_values("norman_symbol").reset_index(drop=True)
    if atp.empty or atp.duplicated(["norman_symbol"]).any() or atp.wessels_symbol.duplicated().any():
        raise ValueError("The figure requires one alias pair per ATP synthase gene.")

    ink, muted = "#202A36", "#4F5964"
    settings = {"font.family": "DejaVu Sans", "svg.fonttype": "none", "svg.hashsalt": "cdse-complex-v"}
    with plt.rc_context(settings):
        fig, axes = plt.subplots(1, 3, figsize=(9.4, 6.9), gridspec_kw={"width_ratios": [1.2, 1.22, 1.22]})
        fig.subplots_adjust(left=.055, bottom=.14, right=.963, top=.79, wspace=.20)
        fig.text(.055, .943, "Complex V is visible under two naming systems", fontsize=19, weight="bold", color=ink)
        fig.text(.055, .897, "Each row is one ATP synthase gene matched by Ensembl ID across both screens.",
                 fontsize=11, color=muted)
        for ax in axes:
            ax.set_ylim(len(atp)-.4, -.6)
            for row in range(0, len(atp), 2):
                ax.axhspan(row-.48, row+.48, color="#F3F4F1", lw=0, zorder=0)
            ax.tick_params(left=False, labelleft=False)
            ax.spines[:].set_visible(False)

        labels = axes[0]
        labels.set_xlim(0, 1)
        labels.set_xticks([])
        labels.set_title("Norman  →  Wessels", loc="left", fontsize=11, weight="bold", pad=8, color=ink)
        for row in atp.itertuples():
            labels.text(.025, row.Index, row.norman_symbol, va="center", color=muted, fontsize=9.5)
            labels.text(.465, row.Index, "→", va="center", color="#737C80", fontsize=9)
            labels.text(.55, row.Index, row.wessels_symbol, va="center", color=ink, fontsize=9.5, weight="semibold")

        for ax, screen, title, color in zip(axes[1:], ("norman", "wessels"),
                                             ("Norman K562 controls", "Wessels THP-1 controls"),
                                             ("#9A413D", "#16746F")):
            detection = atp[f"{screen}_control_detection_fraction"]
            if detection.isna().any() or not detection.between(0, 1).all():
                raise ValueError(f"Invalid detection fractions for {screen}.")
            ax.barh(atp.index, detection, color=color, height=.42, zorder=2)
            for row, value in enumerate(detection):
                ax.text(value+.016, row, f"{value:.1%}", fontsize=8.2, va="center", color=ink)
            ax.axvline(.05, color=ink, lw=.85, ls=(0,(2,2)), zorder=3)
            ax.set_xlim(0, 1.17)
            ax.set_xticks([0, .5, 1])
            ax.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
            ax.tick_params(axis="x", colors=muted, labelsize=8, length=2)
            ax.set_title(title, loc="left", fontsize=11, weight="bold", pad=8, color=ink)
        fig.text(.055, .068, "Bars show the fraction of reference cells with at least one detected transcript. Dashed line marks the 5% threshold.",
                 fontsize=9, color=muted)
        fig.text(.055, .039, "Eligibility also requires at least 1 pooled CPM in both screens and exclusion of directly targeted genes.",
                 fontsize=9, color=muted)
        fig.savefig(args.freeze_dir / "complex-v-controls.png", dpi=180, metadata={"Software": "CDSE"})
        fig.savefig(args.freeze_dir / "complex-v-controls.svg", metadata={"Date": None})
        plt.close(fig)


if __name__ == "__main__":
    main()
