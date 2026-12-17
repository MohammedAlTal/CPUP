import numpy as np
import pandas as pd


def direction_sensitivity(predictions, fits, singles, doubles):
    """Assess signs in disjoint halves and summarize the effect of small parents and large departures."""
    grouped = predictions.groupby("program_id", sort=True)
    records, thresholds = [], []
    for program, rows in grouped:
        rows = rows.sort_values("pair_id").copy()
        scale = rows.scale.unique().item()
        normalized = {half: values[program] / scale for half, values in singles.items()}
        # Half-score differences estimate sampling variability in the original full single response.
        floor = .5 * np.sqrt(np.mean((normalized["A"] - normalized["B"]) ** 2))
        cols = ["pair_id", "program_id", "endpoint_label", "role", "development_fold"]
        frame = rows[cols].copy()
        coef = fits.loc[program].loc[rows.development_fold]
        for half, scores in normalized.items():
            a = scores.loc[rows.target_a].to_numpy()
            b = scores.loc[rows.target_b].to_numpy()
            obs = doubles[half].loc[rows.pair_id, program].to_numpy() / scale
            total = a + b
            correction = (coef.intercept + coef.coefficient_sum * (total - coef.train_mean_sum)
                          / coef.train_divisor_sum).to_numpy()
            forecast = total + correction
            if not np.isfinite(np.r_[a, b, obs, forecast, floor]).all():
                raise ValueError("Invalid parent, double or calibration value in the half-cell check.")
            if half == "full":
                np.testing.assert_allclose(np.column_stack([a, b, obs, forecast]),
                                           rows[["parent_a", "parent_b", "observed", "predicted"]],
                                           atol=1e-10, rtol=0)
                frame["small_parent"] = (np.abs(a) <= floor) | (np.abs(b) <= floor)
            tied_parent = (a == 0) | (b == 0)
            frame[f"parents_{half}"] = np.select([tied_parent, np.sign(a) == np.sign(b)],
                                                  ["zero", "same"], default="opposite")
            diff = obs - total
            frame[f"direction_{half}"] = np.select([diff > 1e-12, diff < -1e-12],
                                                   ["above", "below"], default="tied")
            frame[f"departure_{half}"] = diff
            frame[f"miss_{half}"] = obs - forecast
            frame[f"correction_{half}"] = correction
        for fold in sorted(rows.development_fold.unique()):
            held = frame.development_fold.eq(fold)
            cutoff = frame.loc[~held, "departure_full"].abs().quantile(.90)
            thresholds.append({"program_id": program, "held_fold": fold, "single_noise_scale": floor,
                               "large_departure_cutoff": cutoff, "n_training_pairs": int((~held).sum())})
            frame.loc[held, "large_cutoff"] = cutoff
        records.append(frame)
    return pd.concat(records, ignore_index=True), pd.DataFrame(thresholds)
