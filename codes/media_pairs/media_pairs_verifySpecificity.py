"""Independently audit the Mediator comparison against archived Wessels measurements."""

import argparse
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd


def verify_specificity(root: Path, results: Path):
    """Recompute fold cutoffs, reciprocal-array calls and split counts from Wessels RNA scores."""
    program = "ribosome_biogenesis_nucleolar"
    archive = root / "results/knockdown_replication"
    full = pd.read_csv(archive / "full-residuals.csv.gz").query("program_id == @program").set_index("pair_id")
    halves = pd.read_csv(archive / "half-residuals.csv.gz").query("program_id == @program")
    orders = pd.read_csv(archive / "guide-order-residuals.csv.gz").query("program_id == @program")
    orders = orders.set_index(["pair_id", "assignment", "half"], verify_integrity=True)
    previous = pd.read_csv(root / "results/mediator_followup/order-summary.csv").query("program_id == @program")
    markers = pd.read_csv(root / "results/shared_panel_freeze/markers.csv").query("program_id == @program")
    if len(markers) != 48 or markers.stable_gene_id.nunique() != 48 or len(full) != 136:
        raise ValueError("The source program, markers or calibration cohort changed.")
    np.testing.assert_allclose(markers.weight, 1 / 48)

    inventory = pd.read_csv(root / "results/mediator_pairs/source/guide-order-support.csv").set_index("pair_id")
    scored = pd.read_csv(results / "pair-comparison.csv").set_index("pair_id", verify_integrity=True)
    views = pd.read_csv(results / "order-views.csv").set_index(["pair_id", "guide_order", "parent_half"], verify_integrity=True)
    expected_pairs = {"+".join(pair) for pair in combinations(("MED13L", "MED14", "MED16", "MED19", "MED22", "MED24"), 2)}
    if set(scored.index) != expected_pairs or set(inventory.index) != expected_pairs:
        raise ValueError("The output should account for each possible assayed Mediator pair.")
    support = pd.read_csv(root / "results/cohort_audit/external-pair-support.csv").query("dataset == 'wessels'")
    support.index = support.target_a + "+" + support.target_b
    sizes = ["n_cells", "single_a_cells", "single_b_cells"]
    np.testing.assert_array_equal(scored[sizes], support.loc[scored.index, sizes])
    order_sizes = ["order_1_cells", "order_2_cells"]
    np.testing.assert_array_equal(scored[order_sizes], inventory.loc[scored.index, order_sizes])
    eligible = support.loc[scored.index, "eligible"].astype(bool)
    comparable = eligible & scored[order_sizes].min(axis=1).ge(30)
    np.testing.assert_array_equal(scored.pooled_eligible, eligible)
    np.testing.assert_array_equal(scored.order_eligible, comparable)
    if scored.loc[~eligible, "pooled_min_ratio"].notna().any() or scored.loc[~comparable, "strict_above"].notna().any():
        raise ValueError("An unsupported response received a score.")
    if len(views) != 4 * comparable.sum() or set(views.index.get_level_values(0)) != set(scored.index[comparable]):
        raise ValueError("Reciprocal order coverage changed.")

    columns = ["log_on_log_residual", "linear_on_log_residual", "log_on_cpm_residual", "linear_on_cpm_residual"]
    ratio_cols = [col.replace("_residual", "_ratio") for col in columns]
    cutoff_cols = [col.replace("_residual", "_cutoff") for col in columns]
    exported_pooled = pd.read_csv(results / "pooled-views.csv").set_index("pair_id", verify_integrity=True)
    exported_mixed = pd.read_csv(results / "mixed-half-views.csv").set_index(["pair_id", "seed", "half"], verify_integrity=True)
    if set(exported_pooled.index) != set(scored.index[eligible]) or len(exported_mixed) != 20 * eligible.sum():
        raise ValueError("Pooled or mixed-half detail coverage changed.")
    for pair, output in scored.loc[eligible].iterrows():
        row = full.loc[pair]
        other = full.loc[full.development_fold.ne(row.development_fold), columns]
        cutoff = np.percentile(np.abs(other.to_numpy()), 90, axis=0)
        ratio = row[columns].to_numpy(dtype=float) / cutoff
        pp = exported_pooled.loc[pair]
        np.testing.assert_allclose(pp[ratio_cols].to_numpy(float), ratio)
        np.testing.assert_allclose(pp[cutoff_cols].to_numpy(float), cutoff)
        native = ["observed_log", "log_null_log", "linear_null_log", "observed_cpm", "log_null_cpm", "linear_null_cpm"]
        np.testing.assert_allclose(output[["pooled_" + name for name in native]].to_numpy(float), row[native].to_numpy(float))
        above, below = ratio.min() > 1, ratio.max() < -1
        direction = "above" if above else "below" if below else "ordinary"
        if output.pooled_direction != direction:
            raise ValueError(f"{pair}: pooled direction mismatch.")
        np.testing.assert_allclose([output.pooled_min_ratio, output.pooled_max_ratio], [ratio.min(), ratio.max()])
        split = halves.loc[halves.pair_id.eq(pair)].set_index(["seed", "half"], verify_integrity=True).sort_index()
        if split.index.tolist() != [(seed, half) for seed in range(4500, 4510) for half in ("A", "B")]:
            raise ValueError(f"{pair}: incomplete mixed-split measurements.")
        mixed = split[columns].to_numpy().reshape(10, 2, 4) / cutoff
        printed = exported_mixed.loc[pair].loc[split.index]
        np.testing.assert_allclose(printed[ratio_cols], mixed.reshape(-1, 4))
        np.testing.assert_array_equal([output.mixed_splits_above, output.mixed_splits_below],
                                      [(mixed > 1).all(axis=(1, 2)).sum(), (mixed < -1).all(axis=(1, 2)).sum()])
        if not comparable.loc[pair]:
            continue
        for order, parent, assignment in [(1, "A", "primary"), (2, "B", "primary"),
                                          (2, "A", "swapped"), (1, "B", "swapped")]:
            view = views.loc[(pair, order, parent)]
            if (view.assignment != assignment or view.double_cells != output[f"order_{order}_cells"]
                    or view.construct != output[f"order_{order}_construct"]):
                raise ValueError(f"{pair}: incorrect reciprocal construct or reference half.")
            values = orders.loc[(pair, assignment, parent), columns].to_numpy(dtype=float) / cutoff
            np.testing.assert_allclose(view[ratio_cols].to_numpy(float), values)
            np.testing.assert_allclose(view[cutoff_cols].to_numpy(float), cutoff)
            np.testing.assert_allclose([view.min_ratio, view.max_ratio], [values.min(), values.max()])
            order_above, order_below = values.min() > 1, values.max() < -1
            if view.direction != ("above" if order_above else "below" if order_below else "ordinary"):
                raise ValueError(f"{pair}: incorrect physical guide order decision.")
            above &= order_above
            below &= order_below
        np.testing.assert_array_equal([output.strict_above, output.strict_below], [above, below])

    for row in previous.itertuples():
        old_min = (scored.loc[row.pair_id].pooled_min_ratio if row.guide_order == 0 else
                   views.loc[(row.pair_id, row.guide_order, row.parent_half)].min_ratio)
        np.testing.assert_allclose(old_min, row.weakest_aligned_ratio, rtol=1e-11)
    return len(scored), int(eligible.sum()), int(comparable.sum()), len(views)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--results-dir", type=Path)
    args = parser.parse_args()
    total, pooled, reciprocal, views = verify_specificity(args.root, args.results_dir or args.root / "results/mediator_pairs")
    print(f"Verified {total} assayed pairs, {pooled} pooled pairs, {reciprocal} reciprocal pairs and {views} order/reference views.")
