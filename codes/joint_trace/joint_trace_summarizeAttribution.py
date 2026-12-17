"""Attribute the Norman co-response ridge advantage to its scored programs and check parent omissions."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from ..local_adaptation_review.pair_bootstrap import pair_bootstrap
from ..random_family_review.family_contrast import family_contrast
from ..random_family_review.holm_probabilities import holm_probabilities
from .max_statistic import max_statistic
from .target_omissions import target_omissions


def summarize_attribution(losses, pairs, programs, output, *, program_labels=None):
    """Decompose the registered mean gain and summarize how each score changes on omitting one target."""
    losses = np.asarray(losses, dtype=float)
    programs = pd.Index(programs, name="program")
    pairs = pairs[["target_a", "target_b", "development_fold"]].reset_index(drop=True)
    if (losses.shape != (500, 104, 32) or len(pairs) != 104 or len(programs) != 32 or not programs.is_unique
            or pairs.isna().any().any() or programs.hasnans or not np.isfinite(losses).all() or (losses < 0).any()
            or set(pairs.development_fold) != {1, 2, 3, 4, 5}
            or len(set(map(frozenset, zip(pairs.target_a, pairs.target_b)))) != len(pairs)
            or pairs.target_a.eq(pairs.target_b).any()):
        raise ValueError("Expected matched losses from 500 assignments, 104 unique double pairs, 32 programs and 5 folds.")
    order = pairs.sort_values(["development_fold", "target_a", "target_b"]).index.to_numpy()
    losses, pairs = losses[:, order, :], pairs.iloc[order].reset_index(drop=True)
    folds = pairs.development_fold.to_numpy()
    weights = pair_bootstrap(folds, draws=4000, seed=4480)
    pair_gain = losses[1:].mean(axis=0) - losses[0]
    fold_gains = np.stack([pair_gain[folds == fold].mean(axis=0) for fold in np.unique(folds)])
    by_program = pd.DataFrame([family_contrast(losses[:, :, k], weights) for k in range(len(programs))], index=programs)
    by_program["n_positive_folds"] = (fold_gains > 0).sum(axis=0)
    by_program["z_observed"], by_program["n_max_as_good"], by_program["p_maxT"] = max_statistic(losses.mean(axis=1))
    by_program["p_holm"] = holm_probabilities(by_program.p_one_sided)
    overall = family_contrast(losses.mean(axis=2), weights)
    by_program["contribution"] = by_program.advantage / len(programs)
    if overall["advantage"] != 0:
        by_program["share_of_net_gain_pct"] = 100 * by_program.contribution / overall["advantage"]
    else:
        by_program["share_of_net_gain_pct"] = np.nan
    np.testing.assert_allclose(by_program.contribution.sum(), overall["advantage"], atol=1e-12, rtol=0)
    omitted, program_omitted = target_omissions(losses, pairs, programs)
    deltas = program_omitted.groupby("program").advantage
    by_program["n_positive_omissions"] = program_omitted.advantage.gt(0).groupby(program_omitted.program).sum()
    by_program["min_omission_advantage"] = deltas.min()
    by_program["max_omission_advantage"] = deltas.max()
    by_program["n_pairs"] = len(pairs)
    by_program["n_draws"] = len(losses) - 1
    by_program["n_omissions"] = len(omitted)
    by_program = by_program.reset_index().sort_values(["advantage", "program"], ascending=[False, True])
    if program_labels is not None:
        labels = pd.Series(program_labels)
        if (not labels.index.is_unique or set(labels.index) != set(programs) or labels.isna().any()
                or not labels.map(lambda label: isinstance(label, str) and bool(label.strip())).all()):
            raise ValueError("Expected one nonempty label for every frozen primary program.")
        by_program.insert(1, "endpoint_label", by_program.program.map(labels))
    by_program.insert(0, "rank", np.arange(1, len(programs) + 1))
    overall.update(n_pairs=len(pairs), n_draws=len(losses) - 1, n_programs=len(programs), n_omissions=len(omitted),
                   n_positive_programs=int(by_program.advantage.gt(0).sum()), n_positive_omissions=int(omitted.advantage.gt(0).sum()),
                   min_omission_advantage=omitted.advantage.min(), max_omission_advantage=omitted.advantage.max())
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    by_program.to_csv(output / "program-gains.csv", index=False, float_format="%.12g")
    omitted.to_csv(output / "target-omissions.csv", index=False, float_format="%.12g")
    program_omitted.to_csv(output / "program-target-omissions.csv.gz", index=False, float_format="%.12g",
                           compression={"method": "gzip", "mtime": 0})
    pd.DataFrame([overall]).to_csv(output / "overall.csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd(), help="Project root with frozen program labels")
    parser.add_argument("--losses", type=Path, required=True, help="Replayed development pair-by-program NPZ")
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    registry = pd.read_csv(args.root / "results/shared_panel_freeze/endpoints.csv").query("role == 'primary'")
    labels = registry.set_index("program_id", verify_integrity=True).endpoint_label
    with np.load(args.losses, allow_pickle=False) as data:
        pairs = pd.DataFrame({k: data[k] for k in ("target_a", "target_b", "development_fold")})
        summarize_attribution(data["losses"], pairs, data["programs"],
                              args.output_dir or args.root / "results/coresponse_attribution", program_labels=labels)
