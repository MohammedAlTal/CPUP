"""Identify Norman perturbation pairs that account for uncertainty in two DNA-repair RNA programs."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from ..cross_panel_review.endpoint_groups import endpoint_groups
from ..group_adaptation_review.paired_error_arrays import MODELS, paired_error_arrays
from ..local_adaptation.budgets import BUDGETS
from ..local_adaptation_review.pair_bootstrap import pair_bootstrap
from .pair_components import pair_components


def review_repair_pairs(root, output):
    """Rank pairs within each program and check exact variance against the archived Monte Carlo analysis."""
    directory = Path(root) / "results/cycle_adaptation"
    group = "Cell cycle and DNA repair"
    roster = endpoint_groups().drop(index="g1s_replication")
    programs = roster.index[roster.endpoint_group.eq(group)].tolist()
    focus = {"homologous_recombination_fanconi", "dna_replication_fork"}
    ids = ["source", "destination", "assay", "panel_id", "pair_id", "budget", "endpoint_group"]
    rows = pd.read_csv(directory / "program-pair-errors.csv.gz", dtype={key: "category" for key in ids},
                       usecols=[*ids, "outer_fold", "draw", "n_local", "n_programs", *MODELS])
    register_path = Path(root) / "results/local_adaptation/sampling-orders.csv.gz"
    baseline = pd.read_csv(directory / "program-influence.csv", dtype={"budget": str})
    if (len(programs) != 7 or set(rows.source) != {"wessels"} or set(rows.destination) != {"norman"}
            or set(rows.assay) != {"original", "cell_cycle"} or set(rows.endpoint_group) != {group}
            or not rows.n_programs.eq(1).all()):
        raise ValueError("Expected both seven-program assay scores for Wessels-to-Norman transfer.")
    # An evaluation pair belongs to the outer fold whose training pool excludes that pair.
    orders = pd.read_csv(register_path, usecols=["destination", "pair_id", "outer_fold", "draw"])
    training = orders.loc[orders.destination.eq("norman")]
    if set(training.draw) != set(range(40)) or training.groupby(["outer_fold", "draw"]).ngroups != 200:
        raise ValueError("The archived five folds and forty training draws are required.")
    records, checks = [], []
    with threadpool_limits(limits=1):
        for assay, sample in rows.groupby("assay", observed=True):
            pair_register = sample[["pair_id", "outer_fold"]].drop_duplicates().sort_values(["outer_fold", "pair_id"])
            folds, errors, _ = paired_error_arrays(sample, "panel_id", programs)
            np.testing.assert_array_equal(folds, pair_register.outer_fold)
            pair_ids = pair_register.pair_id.astype(str).to_numpy()
            if len(pair_ids) != 104:
                raise ValueError("Expected exactly 104 held-out Norman development pairs.")
            for (f, _), pool in training.groupby(["outer_fold", "draw"]):
                if not pool.pair_id.is_unique or set(pool.pair_id) != set(pair_ids[folds != f]):
                    raise ValueError("Archived calibration orders do not match the evaluation folds.")
            weights = pair_bootstrap(folds)
            adapted, local, addition, frozen = np.moveaxis(errors, -1, 0)
            local_full = local[:, :, -1]
            margins = 0.1 * frozen + 0.9 * local_full[:, :, None] - adapted
            groups = margins.mean(axis=1)
            n_pairs, n_programs, n_budgets = margins.shape
            bootstrap = (weights @ margins.reshape(n_pairs, -1)).reshape(-1, n_programs, n_budgets)
            group_boot = bootstrap.mean(axis=1)
            group_sdev = group_boot.std(axis=0, ddof=1)
            bootstrap_centered = bootstrap - bootstrap.mean(axis=0)
            group_boot_centered = group_boot - group_boot.mean(axis=0)
            cov_mc = (bootstrap_centered * group_boot_centered[:, None, :]).sum(axis=0) / (len(weights) - 1)
            cov_share_mc = 100 * cov_mc / (n_programs * group_sdev**2)
            for k, budget in enumerate(BUDGETS):
                group_cov_sum = 0.0
                for j, panel in enumerate(programs):
                    info = pair_components(margins[:, j, k], groups[:, k], folds, n_programs)
                    score = pd.DataFrame(info)
                    variance = score.variance_component.sum()
                    group_variance = (score.group_fold_centered_margin**2).sum() / n_pairs**2
                    group_cov_sum += score.group_cov_component.sum()
                    rank = score.variance_share_pct.rank(ascending=False, method="min")
                    top = rank.le(5)
                    checks.append(dict(
                        source="wessels", destination="norman", assay=assay, panel_id=panel, budget=budget,
                        n_pairs=n_pairs, n_draws=40, program_margin=margins[:, j, k].mean(),
                        group_margin=groups[:, k].mean(), exact_program_se=np.sqrt(variance),
                        bootstrap_program_se=bootstrap[:, j, k].std(ddof=1), exact_group_se=np.sqrt(group_variance),
                        bootstrap_group_se=group_sdev[k], exact_group_cov_share_pct=score.group_cov_share_pct.sum(),
                        bootstrap_group_cov_share_pct=cov_share_mc[j, k], top5_count=int(top.sum()),
                        top5_share_pct=score.loc[top, "variance_share_pct"].sum()))
                    if panel in focus:
                        score = score.assign(source="wessels", destination="norman", assay=assay, panel_id=panel,
                                             budget=budget, n_local=n_pairs - np.bincount(folds)[folds] if budget == "full" else int(budget),
                                             outer_fold=folds, pair_id=pair_ids, variance_rank=rank,
                                             adapted_mae=adapted[:, j, k], local_mae=local[:, j, k],
                                             full_local_ridge_mae=local_full[:, j], addition_mae=addition[:, j, k],
                                             frozen_source_mae=frozen[:, j, k])
                        records.append(score)
                np.testing.assert_allclose(group_cov_sum, group_variance, atol=1e-14, rtol=1e-10)

    summary = pd.DataFrame(checks)
    keys = ["assay", "panel_id", "budget"]
    previous = baseline.set_index(keys, verify_integrity=True).loc[summary.set_index(keys).index]
    for observed, expected in (("program_margin","program_margin"), ("group_margin","group_margin"),
                               ("bootstrap_group_cov_share_pct", "variance_share_pct"), ("bootstrap_group_se","group_bootstrap_se")):
        np.testing.assert_allclose(summary[observed], previous[expected], atol=5e-9, rtol=1e-9)
    scores = pd.concat(records, ignore_index=True)
    first = ["source", "destination", "assay", "panel_id", "budget", "n_local", "outer_fold", "pair_id", "variance_rank"]
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    scores[first + [c for c in scores if c not in first]].to_csv(output / "pair-influence.csv", index=False, float_format="%.12g")
    summary.to_csv(output / "variance-checks.csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    review_repair_pairs(args.root, args.output_dir or args.root / "results/repair_pair_influence")
