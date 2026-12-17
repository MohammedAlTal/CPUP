"""Verify the exported MED24 partner comparisons against the earlier Wessels archives."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def verify_partners(root: Path, results: Path):
    """Rebuild the cohort, physical array labels, cutoff ratios and decisions from archived Wessels data."""
    archive = root / "results/knockdown_replication"
    program = "ribosome_biogenesis_nucleolar"
    modes = ["log_on_log", "linear_on_log", "log_on_cpm", "linear_on_cpm"]
    residuals = [mode + "_residual" for mode in modes]
    ratio_cols = [mode + "_ratio" for mode in modes]
    native = ["observed_log", "log_null_log", "linear_null_log", "observed_cpm", "log_null_cpm", "linear_null_cpm"]
    nonpartners = {"MED13L", "MED14", "MED16", "MED19", "MED22", "MED24"}
    support = pd.read_csv(root / "results/cohort_audit/external-pair-support.csv").query("dataset == 'wessels'")
    support = support.loc[support.target_a.eq("MED24") ^ support.target_b.eq("MED24")].copy()
    support["partner"] = support.target_a.where(support.target_b.eq("MED24"), support.target_b)
    support = support.loc[~support.partner.isin(nonpartners)].set_index("partner", verify_integrity=True)
    scores = pd.read_csv(results / "pair-comparison.csv").set_index("partner", verify_integrity=True).sort_index()
    pd.testing.assert_index_equal(scores.index, support.index.sort_values())
    support = support.loc[scores.index]
    cells = ["n_cells", "single_a_cells", "single_b_cells"]
    np.testing.assert_array_equal(scores[cells], support[cells])
    eligible = support[cells].min(axis=1).ge(30)
    np.testing.assert_array_equal(scores.pooled_eligible, eligible)
    array_cols = ["condition", "array_1", "array_1_n", "array_2", "array_2_n"]
    arrays = pd.read_csv(root / "results/wessels_replication/arrays.csv", usecols=array_cols).set_index("condition")
    markers = pd.read_csv(root / "results/shared_panel_freeze/markers.csv").query("program_id == @program")
    np.testing.assert_equal([len(markers), markers.stable_gene_id.nunique()], [48, 48])
    np.testing.assert_allclose(markers.weight, 1 / 48)

    full = pd.read_csv(archive / "full-residuals.csv.gz").query("program_id == @program").set_index("pair_id")
    halves = pd.read_csv(archive / "half-residuals.csv.gz").query("program_id == @program")
    orders = pd.read_csv(archive / "guide-order-residuals.csv.gz").query("program_id == @program")
    orders = orders.set_index(["pair_id", "assignment", "half"], verify_integrity=True)
    views = pd.read_csv(results / "order-views.csv").set_index(["pair_id", "order_label", "parent_half"], verify_integrity=True)
    np.testing.assert_equal(len(full), 136)
    count = 0
    for partner, score in scores.iterrows():
        a, b = support.loc[partner, ["target_a", "target_b"]]
        pair = a + "+" + b
        if pair != score.pair_id:
            raise ValueError(f"{partner}: incorrect target or partner.")
        if not eligible.loc[partner]:
            if score.order_eligible or pd.notna(score.pooled_direction) or pd.notna(score.strict_above):
                raise ValueError(f"{pair}: unsupported pair has a decision.")
            continue
        arrays_row = arrays.loc[a + "_" + b]
        counts = {arrays_row.array_1: arrays_row.array_1_n, arrays_row.array_2: arrays_row.array_2_n}
        constructs = {"MED24 first": "MED24_g1:" + partner + "_g2",
                      "Partner first": partner + "_g1:MED24_g2"}
        density = [counts.get(label, 0) for label in constructs.values()]
        np.testing.assert_array_equal([score.med24_first_cells, score.partner_first_cells, score.n_cells],
                                      [*density, sum(density)])
        comparable = min(density) >= 30
        np.testing.assert_equal(bool(score.order_eligible), comparable)
        raw = full.loc[pair]
        threshold = np.percentile(full.loc[full.development_fold.ne(raw.development_fold), residuals].abs(), 90, axis=0)
        pooled = raw[residuals].to_numpy(float) / threshold
        np.testing.assert_allclose(score[["pooled_" + k for k in native]].to_numpy(float), raw[native].to_numpy(float))
        delta = raw.observed_log - raw.log_null_log
        np.testing.assert_allclose(score.pooled_log_departure, delta)
        np.testing.assert_array_equal([score.pooled_log_above_addition, score.pooled_log_smaller_decline],
                                      [delta > 0, delta > 0 and raw.observed_log < 0])
        np.testing.assert_allclose([score.pooled_min_ratio, score.pooled_max_ratio], [pooled.min(), pooled.max()])
        label = "above" if pooled.min() > 1 else "below" if pooled.max() < -1 else "ordinary"
        np.testing.assert_equal(score.pooled_direction, label)
        splits = halves.loc[halves.pair_id.eq(pair)].set_index(["seed", "half"], verify_integrity=True).sort_index()
        np.testing.assert_array_equal(splits.index.tolist(), [(s, h) for s in range(4500, 4510) for h in ("A", "B")])
        mixed = (splits[residuals].to_numpy() / threshold).reshape(10, 2, 4)
        np.testing.assert_array_equal([score.mixed_splits_above, score.mixed_splits_below],
                                      [(mixed > 1).all(axis=(1, 2)).sum(), (mixed < -1).all(axis=(1, 2)).sum()])
        if not comparable:
            if pd.notna(score.strict_above) or pd.notna(score.strict_below):
                raise ValueError(f"{pair}: reciprocal guides have insufficient cells.")
            continue

        counts_above, counts_below, values = [], [], []
        for name, construct in constructs.items():
            lexical_first = construct == min(constructs.values())
            order_values = []
            for half in ("A", "B"):
                assignment = "primary" if (half == "A") == lexical_first else "swapped"
                measured = orders.loc[(pair, assignment, half), residuals].to_numpy(float) / threshold
                view = views.loc[(pair, name, half)]
                if view.construct != construct or view.double_cells != counts[construct] or view.assignment != assignment:
                    raise ValueError(f"{pair}: physical order or reference half mislabeled.")
                np.testing.assert_allclose(view[ratio_cols].to_numpy(float), measured)
                np.testing.assert_allclose([view.min_ratio, view.max_ratio], [measured.min(), measured.max()])
                order_values.append(measured)
                count += 1
            values.extend(order_values)
            counts_above.append(int((np.array(order_values) > 1).all(axis=1).sum()))
            counts_below.append(int((np.array(order_values) < -1).all(axis=1).sum()))
        np.testing.assert_allclose([score.order_min_ratio, score.order_max_ratio], [np.min(values), np.max(values)])
        np.testing.assert_equal(score.order_measurements_above_zero_of_16, np.count_nonzero(np.array(values) > 0))
        for side, passes in [("above", counts_above), ("below", counts_below)]:
            np.testing.assert_array_equal([score["med24_first_views_" + side], score["partner_first_views_" + side],
                                           score["order_views_" + side]], [*passes, sum(passes)])
            np.testing.assert_equal(score["strict_" + side], bool(sum(passes) == 4 and label == side))
    if len(views) != count:
        raise ValueError("Unexpected guide-order or reference rows.")
    return len(scores), int(eligible.sum()), count // 4, count


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--results-dir", type=Path)
    args = parser.parse_args()
    total, pooled, comparable, views = verify_partners(args.root, args.results_dir or args.root / "results/med24_partners")
    print(f"Verified {total} partners, {pooled} pooled scores, {comparable} reciprocal comparisons and {views} guide/reference views.")
