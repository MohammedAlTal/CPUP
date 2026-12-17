import numpy as np

from .review_inputs import CUTOFFS, KEYS, MODELS, RESIDUALS


def candidate_checks(scored, candidates):
    """Test the original signed nomination across all four measurements and report the weakest margin in each half."""
    target = candidates.rename(columns={"direction": "full_direction"})
    matched = scored.merge(target[[*KEYS, "full_direction"]], on=KEYS, validate="many_to_one")
    residuals = matched[RESIDUALS].to_numpy()
    sign = np.where(matched.full_direction.eq("above"), 1, -1)[:, None]
    ratios = sign * residuals / matched[CUTOFFS].to_numpy()
    weakest = np.argmin(ratios, axis=1)
    i = np.arange(len(matched))
    matched["pass"] = matched.direction.eq(matched.full_direction)
    matched["sign_agreement"] = (sign * residuals > 0).all(axis=1)
    matched["half_cutoff_pass"] = matched.half_direction.eq(matched.full_direction)
    matched["min_ratio"] = ratios[i, weakest]
    matched["limiting_readout"] = np.asarray(MODELS)[weakest]
    matched["limiting_residual"] = residuals[i, weakest]
    matched["limiting_cutoff"] = matched[CUTOFFS].to_numpy()[i, weakest]
    matched["any_clipped"] = matched.negative_linear_markers.gt(0) | matched.negative_log_markers.gt(0)
    detail = ["direction", "pass", "sign_agreement", "half_cutoff_pass", "min_ratio", "limiting_readout",
              "limiting_residual", "limiting_cutoff", "any_clipped"]
    keys = ["seed", *KEYS]
    split = matched.set_index([*keys, "half"], verify_integrity=True)[detail].unstack("half")
    split.columns = [f"{half}_{name}" for name, half in split.columns]
    split = split.reset_index()
    split["confirmed"] = split.A_pass & split.B_pass
    split["n_halves_passing"] = split.A_pass.astype(int) + split.B_pass.astype(int)
    split["sign_agreement"] = split.A_sign_agreement & split.B_sign_agreement
    split["half_cutoff_confirmed"] = split.A_half_cutoff_pass & split.B_half_cutoff_pass
    split["weakest_ratio"] = np.minimum(split.A_min_ratio, split.B_min_ratio)
    counts = split.groupby(KEYS).agg(n_seed_passes=("confirmed", "sum"),
                                     n_half_cutoff_seed_passes=("half_cutoff_confirmed", "sum")).reset_index()
    decision = split.loc[split.seed.eq(4480)].merge(counts, on=KEYS, validate="one_to_one")
    decision = target.rename(columns={"full_direction": "direction", "rank": "full_rank_in_direction"}).merge(
        decision, on=KEYS, validate="one_to_one")
    decision["stable_8_of_10"] = decision.n_seed_passes.ge(8)
    decision["confirmed_and_stable_8_of_10"] = decision.confirmed & decision.stable_8_of_10
    front = ["pair_id", "program_id", "endpoint_label", "direction", "confirmed", "n_halves_passing",
             "sign_agreement", "half_cutoff_confirmed", "n_seed_passes", "stable_8_of_10",
             "confirmed_and_stable_8_of_10", "weakest_ratio", "A_min_ratio", "B_min_ratio"]
    return decision[front + [col for col in decision if col not in front]], split
