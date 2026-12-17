import numpy as np
import pandas as pd


def scale_error_tables(forecasts):
    """Compare both physical forecasts in each readout, averaging programs within each pair first."""
    pair_keys = ["development_fold", "pair_id", "target_a", "target_b"]
    program_keys = ["program_id", "endpoint_label"]
    errors, folds, programs, pairs = [], [], [], []
    for role, rows in forecasts.groupby("role", sort=True):
        feasible = rows.negative_linear_markers.eq(0) & rows.negative_log_markers.eq(0)
        for support, subset in [("all", rows), ("common_feasible", rows.loc[feasible])]:
            if subset.empty:
                continue
            for space in ["log", "cpm"]:
                values = subset[[*pair_keys, *program_keys]].copy()
                for model in ["log", "linear"]:
                    native = (subset[f"observed_{space}"] - subset[f"{model}_null_{space}"]).abs()
                    values[f"{model}_mae_native"] = native
                    values[f"{model}_mae"] = native / subset[f"{space}_scale"]
                metrics = ["log_mae", "linear_mae"]
                by_pair = values.groupby(pair_keys)[metrics].mean().reset_index()
                by_pair["n_pair_programs"] = values.groupby(pair_keys).size().to_numpy()
                header = {"role": role, "support": support, "score_space": space}
                pairs.append(by_pair.assign(**header))
                by_program = values.groupby(program_keys)[[*metrics, "log_mae_native", "linear_mae_native"]].mean()
                programs.append(by_program.assign(n_pairs=values.groupby(program_keys).size(), **header).reset_index())
                by_fold = by_pair.groupby("development_fold")[metrics].mean()
                by_fold["n_pairs"] = by_pair.groupby("development_fold").size()
                by_fold["n_pair_programs"] = by_pair.groupby("development_fold").n_pair_programs.sum()
                folds.append(by_fold.assign(**header).reset_index())
                difference = (by_pair.linear_mae - by_pair.log_mae).to_numpy()
                draws = np.random.default_rng(4480).integers(len(by_pair), size=(10000, len(by_pair)))
                low, high = np.quantile(difference[draws].mean(axis=1), [.025, .975])
                errors.append({**header, "n_pairs": len(by_pair), "n_programs": subset.program_id.nunique(),
                               "n_pair_programs": len(subset), **by_pair[metrics].mean().to_dict(),
                               "delta_mae": difference.mean(), "ci_low": low, "ci_high": high,
                               "n_pairs_favor_linear": int((difference < 0).sum()),
                               "n_pairs_favor_log": int((difference > 0).sum())})
    return {"scale-errors.csv": pd.DataFrame(errors), "fold-errors.csv": pd.concat(folds, ignore_index=True),
            "pair-errors.csv": pd.concat(pairs, ignore_index=True),
            "program-errors.csv": pd.concat(programs, ignore_index=True)}
