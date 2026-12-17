"""Compare biological and randomized panel predictions on the same development pairs."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from ..local_adaptation_review.pair_bootstrap import pair_bootstrap
from .family_contrast import family_contrast
from .holm_probabilities import holm_probabilities


def review_random_families(root, pair_loss_path, output_dir, n_draws=499):
    """Align pairs over draws, compute paired advantages and adjust across families and screens."""
    root, output_dir = Path(root), Path(output_dir)
    scores = pd.read_csv(pair_loss_path)
    if scores.duplicated(["dataset", "family", "target_a", "target_b", "draw"]).any():
        raise ValueError("Duplicate pair scores.")
    reference = pd.read_csv(root / "results/family_review/development-ranked-families.csv")
    reference = reference.set_index(["dataset", "family"]).sort_index()
    if len(reference) != 10 or set(reference.index) != set(scores.groupby(["dataset", "family"]).groups):
        raise ValueError("Expected the original ten screen and family comparisons.")
    rows = []
    for (screen, family), data in scores.groupby(["dataset", "family"], sort=True):
        source = reference.loc[(screen, family)]
        matrix = data.pivot(index="draw", columns=["development_fold", "target_a", "target_b"],
                            values=["ensemble_mae", "ridge_mae"]).sort_index(axis=1)
        if not np.array_equal(matrix.index.to_numpy(), np.arange(n_draws + 1)):
            raise ValueError(f"Missing draw for {screen} {family}.")
        for model in ("ensemble", "ridge"):
            pair_matrix = matrix[f"{model}_mae"]
            errors = pair_matrix.to_numpy()
            folds = pair_matrix.columns.get_level_values("development_fold").to_numpy()
            if (len(np.unique(folds)) != 5 or errors.shape[1] != source.n_pairs
                    or not np.isfinite(errors).all() or (errors < 0).any()):
                raise ValueError(f"Incomplete matched pairs for {screen} {family} {model}.")
            np.testing.assert_allclose(errors[0].mean(), source[f"{model}_mae"], atol=1e-10, rtol=0)
            result = family_contrast(errors, pair_bootstrap(folds, draws=4000, seed=4480))
            core = source[f"{model}_mae"] + source[f"{model}_gain_over_anchor_only"]
            rows.append(dict(dataset=screen, family=family, model=model, n_draws=n_draws,
                             n_panels=int(source.panels_after_anchor_mask), n_pairs=len(folds),
                             n_endpoints=int(source.n_endpoints), **result, core_mae=core,
                             addition_mae=source.addition_mae,
                             gain_over_core=core - result["biological_mae"],
                             matched_gain_over_core=core - result["matched_mean_mae"],
                             gain_over_addition=source.addition_mae - result["biological_mae"],
                             matched_gain_over_addition=source.addition_mae - result["matched_mean_mae"]))
    summary = pd.DataFrame(rows)
    summary["p_holm"] = summary.groupby("model").p_one_sided.transform(holm_probabilities)
    summary["supported"] = (summary.advantage > 0) & (summary.p_holm <= .05)
    summary = summary.sort_values(["model", "dataset", "family"], ignore_index=True)
    output_dir.mkdir(parents=True, exist_ok=True)
    summary.to_csv(output_dir / "family-comparison.csv", index=False, float_format="%.10g")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", default=Path.cwd(), type=Path)
    parser.add_argument("--pair-errors", type=Path)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--n-draws", default=499, type=int)
    args = parser.parse_args()
    review_random_families(args.root, args.pair_errors or args.root / "results/random_family_models/pair-errors.csv.gz",
                           args.output_dir or args.root / "results/random_family_review", args.n_draws)
