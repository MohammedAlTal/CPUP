"""Plot held-out feature gains for the primary and sensitivity RNA programs."""

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import numpy as np

from ..program_repeatability.program_labels import PROGRAM_LABELS
from .figure_style import DIVERGING, EXTRA_TERMS, FIGURE_STYLE


def plot_program_feature_gains(predictions, endpoints, directory):
    """Map each added feature's MAE gain on one zero-centered scale for all 39 RNA programs."""
    names = {**PROGRAM_LABELS, "ap1_immediate_early": "Early-response RNA",
             "apoptosis_regulators": "Cell-death regulators", "heat_shock_response_hsf1": "Chaperones",
             "hypoxia_hif1_targets": "Hypoxia-associated RNA", "iron_heme_homeostasis": "Iron and heme",
             "myc_targets_core": "MYC-associated growth", "nfkb_targets": "NF-κB feedback"}
    errors = predictions.pivot_table(index="program_id", columns="model", values="abs_error")
    groups = endpoints.set_index("program_id").loc[errors.index, ["role"]].copy()
    groups["short_name"] = groups.index.map(names)
    groups = groups.sort_values(["role", "short_name"], key=lambda values: values.str.casefold())
    gains = errors.loc[groups.index, list(EXTRA_TERMS)].rsub(errors.loc[groups.index, "sum"], axis=0)
    if groups.short_name.isna().any() or groups.role.value_counts().to_dict() != {"primary": 32, "sensitivity": 7}:
        raise ValueError("The program heatmap requires all 32 primary and seven sensitivity readouts.")
    bound = np.ceil(np.abs(gains.to_numpy()).max() * 100) / 100
    norm = Normalize(-max(.01, bound), max(.01, bound))
    with mpl.rc_context(FIGURE_STYLE):
        fig, axes = plt.subplots(2, 1, figsize=(5.25, 8.1), gridspec_kw={"height_ratios": [32, 7]})
        fig.subplots_adjust(left=.449, right=.957, top=.953, bottom=.12, hspace=.15)
        for ax, role in zip(axes, ("primary", "sensitivity")):
            rows = groups.loc[groups.role.eq(role)]
            mesh = ax.pcolormesh(gains.loc[rows.index].to_numpy(), cmap=DIVERGING, norm=norm,
                                 edgecolors="white", linewidth=.35, antialiased=True)
            ax.set_ylim(len(rows), 0)
            ax.set_yticks(np.arange(len(rows)) + .5, rows.short_name, fontsize=8.7)
            ax.tick_params(length=0)
            ax.spines[:].set_visible(False)
            ax.set_xticks(np.arange(len(EXTRA_TERMS)) + .5, ["Difference", "Product", "Both"], fontsize=9)
            ax.xaxis.tick_top()
            ax.tick_params(labeltop=role == "primary")
            ax.text(-.03, 1.011 if role == "primary" else 1.032, role.capitalize(),
                    ha="right", va="bottom", transform=ax.transAxes, fontsize=9.3, weight="semibold")
        colorbar_ax = fig.add_axes([.449, .066, .508, .013])
        colorbar = fig.colorbar(mesh, cax=colorbar_ax, orientation="horizontal", ticks=[norm.vmin, 0, norm.vmax])
        colorbar.outline.set_visible(False)
        colorbar.ax.tick_params(length=2, labelsize=8.5)
        colorbar.set_label("MAE gain over calibrated sum", fontsize=9, labelpad=3.5)
        directory.mkdir(parents=True, exist_ok=True)
        fig.savefig(directory / "feature-gain-by-program.png", dpi=200)
        fig.savefig(directory / "feature-gain-by-program.svg", metadata={"Date": None})
        plt.close(fig)
