"""Decompose the Norman cell-cycle recovery margin and repeat the group analysis after each omission."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from ..group_adaptation_review.group_error_arrays import MODELS, group_error_arrays
from ..group_adaptation_review.paired_error_arrays import paired_error_arrays
from ..local_adaptation.budgets import BUDGETS
from ..local_adaptation_review.first_sustained import first_sustained
from ..local_adaptation_review.pair_bootstrap import pair_bootstrap
from ..local_adaptation_review.recovery_bounds import recovery_bounds
from ..rotation_visuals.panel_labels import GROUPS
from .margin_contributions import margin_contributions


def review_cycle_influence(root, input_path, output):
    """Quantify which program means and paired errors explain the previously reported group uncertainty."""
    group = "Cell cycle and DNA repair"
    directory = root / "results/group_adaptation"
    roster = pd.read_csv(directory / "group-roster.csv")
    programs = roster.loc[roster.endpoint_group.eq(group), "panel_id"].tolist()
    group_index = list(GROUPS).index(group)
    base_keys = ["source", "destination", "assay", "endpoint_group", "budget", "pair_id"]
    columns = [*base_keys, "outer_fold", "draw", "n_local", *MODELS]
    categorical = dict.fromkeys(base_keys, "category")
    old = pd.read_csv(directory / "group-pair-errors.csv.gz", usecols=[*columns, "n_programs"], dtype=categorical)
    old = old.loc[old.source.eq("wessels") & old.destination.eq("norman")]
    new = pd.read_csv(input_path, usecols=[*columns, "panel_id"], dtype={**categorical, "panel_id": "category"})
    if (set(new.source) != {"wessels"} or set(new.destination) != {"norman"} or
            set(new.endpoint_group) != {group} or set(new.panel_id) != set(programs) or len(programs) != 7):
        raise ValueError("Expected seven registered Norman outcomes from the Wessels transfer.")
    archive = pd.read_csv(directory / "group-curves.csv", dtype={"budget": str})
    archive = archive.loc[archive.destination.eq("norman") & archive.endpoint_group.eq(group)]
    index = ["outer_fold", "pair_id"]
    records = []
    with threadpool_limits(limits=1):
        for assay in ["original", "cell_cycle"]:
            groups = old.loc[old.assay.eq(assay)]
            items = new.loc[new.assay.eq(assay)]
            ids = [frame[index].drop_duplicates().sort_values(index).reset_index(drop=True) for frame in (groups, items)]
            pd.testing.assert_frame_equal(ids[0].astype({"pair_id": str}), ids[1].astype({"pair_id": str}))
            folds, group_errors, _ = group_error_arrays(groups)
            program_folds, errors, _ = paired_error_arrays(items, "panel_id", programs)
            np.testing.assert_array_equal(folds, program_folds)
            np.testing.assert_allclose(group_errors[:, group_index], errors.mean(axis=1), atol=1e-10, rtol=0)
            weights = pair_bootstrap(folds)
            group_margins = (0.1 * group_errors[:, :, 0, 3] + 0.9 * group_errors[:, :, -1, 1])[:, :, None] - group_errors[..., 0]
            source = errors[:, :, 0, 3]
            local = errors[:, :, -1, 1]
            margins = (0.1 * source + 0.9 * local)[:, :, None] - errors[..., 0]
            intact = margins.mean(axis=1)
            lower = recovery_bounds(group_margins.reshape(len(folds), -1), weights).reshape(group_margins.shape[1:])[group_index]
            ref = archive.loc[archive.assay.eq(assay)].set_index("budget").loc[list(BUDGETS)]
            np.testing.assert_allclose(lower, ref.simultaneous_lower, atol=1e-10, rtol=0)
            np.testing.assert_allclose(intact.mean(axis=0), ref.recovery_margin, atol=1e-10, rtol=0)
            contrib, shares, se = margin_contributions(margins, weights)
            for j, program in enumerate(programs):
                retained = np.arange(len(programs)) != j
                reduced = group_margins.copy()
                reduced[:, group_index] = margins[:, retained].mean(axis=1)
                omission = reduced[:, group_index].mean(axis=0)
                omission_lower = recovery_bounds(reduced.reshape(len(folds), -1), weights).reshape(reduced.shape[1:])[group_index]
                gap = (source[:, retained] - local[:, retained]).mean()
                first = first_sustained(omission_lower, BUDGETS) if gap > 0 else "undefined"
                records.extend(dict(source="wessels", destination="norman", assay=assay, panel_id=program,
                                    budget=budget, group_margin=intact[:, k].mean(), program_margin=margins[:, j, k].mean(),
                                    mean_contribution=contrib[j, k], variance_share_pct=shares[j, k],
                                    group_bootstrap_se=se[k], group_joint_lower=lower[k],
                                    omission_gap=gap, omission_margin=omission[k], omission_joint_lower=omission_lower[k],
                                    omission_first_supported_budget=first) for k, budget in enumerate(BUDGETS))
    output.mkdir(exist_ok=True, parents=True)
    pd.DataFrame(records).to_csv(output / "program-influence.csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root", type=Path, default=Path.cwd())
    cli.add_argument("--input", type=Path)
    cli.add_argument("--output-dir", type=Path)
    args = cli.parse_args()
    directory = args.root / "results/cycle_adaptation"
    review_cycle_influence(args.root, args.input or directory / "program-pair-errors.csv.gz", args.output_dir or directory)
