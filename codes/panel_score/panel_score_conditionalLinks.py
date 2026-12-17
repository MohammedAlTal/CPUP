"""Summarize what each measured center contributes after the other measured score is included."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def conditional_links(model_dir, output_dir):
    """Compare paired opposite-half errors with and without each measured score and audit coefficient signs."""
    frames = []
    assays = {"glycolytic_enzymes": "g1s_only", "g1s_replication": "glycolysis_only"}
    key = ["pair_id", "panel_id", "input_half", "development_fold"]
    prediction_fields = [*key, "scenario", "seed", "ridge_measured", "observed", "scale"]
    for dataset, seed, n_pairs in [("norman", 4480, 104), ("wessels", 4500, 136)]:
        data = pd.read_csv(model_dir / f"{dataset}-predictions.csv.gz", usecols=prediction_fields)
        data = data.loc[data.seed.eq(seed)]
        fit = pd.read_csv(model_dir / f"{dataset}-fits.csv.gz")
        fit = fit.loc[fit.scenario.eq("mixed") & fit.seed.eq(seed) & fit.arm.eq("measured")]
        fit = fit.set_index(["panel_id", "input_half", "outer_fold"], verify_integrity=True)
        full = data.loc[data.scenario.eq("mixed")].set_index(key, verify_integrity=True).sort_index()
        if len(full) != n_pairs * 30 * 2 or len(fit) != 30 * 2 * 5:
            raise ValueError("The measured-center fit or held-out forecast is incomplete.")
        for center, ablation in assays.items():
            reduced = data.loc[data.scenario.eq(ablation)].set_index(key, verify_integrity=True).sort_index()
            pd.testing.assert_frame_equal(full[["scale", "observed"]], reduced[["scale", "observed"]])
            gain = ((reduced.ridge_measured - full.observed).abs()
                    - (full.ridge_measured - full.observed).abs()) / full.scale
            by_pair = gain.groupby(["panel_id", "pair_id"]).mean()
            beta = fit["beta_measured_" + center].unstack(["input_half", "outer_fold"])
            if beta.isna().any().any() or beta.shape != (30, 10):
                raise ValueError("All ten outer-fit coefficients are needed for each hidden program.")
            rows = by_pair.groupby(level="panel_id").mean().to_frame("conditional_mae_gain")
            rows["pairs_with_lower_error"] = by_pair.gt(0).groupby(level="panel_id").sum()
            rows["median_standardized_beta"] = beta.median(axis=1)
            rows["positive_fits"] = beta.gt(0).sum(axis=1)
            rows["negative_fits"] = beta.lt(0).sum(axis=1)
            eligible = rows.conditional_mae_gain.gt(0) & rows[["positive_fits", "negative_fits"]].max(axis=1).ge(9)
            selected = rows.loc[eligible].sort_index().sort_values(
                "conditional_mae_gain", ascending=False, kind="stable").head(2).index
            rows["shown"] = rows.index.isin(selected)
            if not np.isfinite(rows.conditional_mae_gain).all():
                raise ValueError("The full and ablated forecasts must refer to the same RNA scores.")
            frames.append(rows.reset_index().assign(dataset=dataset, measured=center, n_pairs=n_pairs))
    output_dir.mkdir(exist_ok=True, parents=True)
    pd.concat(frames, ignore_index=True).to_csv(output_dir / "conditional-links.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model-dir", type=Path, default=Path("results/cross_panel_models"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/cross_panel_review"))
    args = parser.parse_args()
    conditional_links(args.model_dir, args.output_dir)
