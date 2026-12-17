import numpy as np
import pandas as pd


def validate_views(root, dataset, predictions, inputs, donors):
    """Match each scored value with its intended opposite-half RNA and check donor, fold and pair boundaries."""
    n = {"norman": 104, "wessels": 136}[dataset]
    programs = pd.Index(inputs["programs"])
    centers = set(inputs["centers"])
    hidden = programs[~programs.isin(centers)]
    source = root / "results"
    if dataset == "norman":
        ref = pd.read_csv(source / "pair_split/pairs.csv").query("split == 'development'")
    else:
        ref = pd.read_csv(source / "wessels_freeze/pairs.csv")
    ref = ref.set_index(ref.target_a + "+" + ref.target_b, verify_integrity=True)
    pair_ids = pd.Index(inputs["pair_ids"])
    if len(pair_ids) != n or set(ref.index) != set(pair_ids):
        raise ValueError("Input pairs do not match the original development cohort.")
    np.testing.assert_array_equal(inputs["folds"], ref.loc[pair_ids, "development_fold"])
    if any(donors.pair_id == donors.shuffled_source_pair_id):
        raise ValueError("Formerly measured pair was used as its own shuffled control.")
    np.testing.assert_array_equal(donors.development_fold, donors.shuffled_source_pair_id.map(ref.development_fold))
    for _, group in donors.groupby(["scenario", "seed"]):
        if not group.pair_id.is_unique or set(group.pair_id) != set(group.shuffled_source_pair_id):
            raise ValueError("The negative control is not a complete pair permutation.")
    comparable = pair_ids[inputs["guide_pair_idx"]] if dataset == "wessels" else None
    side = {"A": 0, "B": 1}
    scales = np.maximum(.05, np.sqrt((inputs["full_single"]**2).mean(axis=0)))
    targets = pd.Index(inputs["targets"])
    if predictions.duplicated(["scenario","seed","input_half","pair_id","panel_id"]).any():
        raise ValueError("Duplicated prediction.")
    if len(hidden) != 30 or set(predictions.panel_id) != set(hidden) or (predictions.input_half == predictions.truth_half).any():
        raise ValueError("Hidden outcomes or orientations are misassigned.")
    required_scenarios = {"mixed","quarter_center","family_parents","glycolysis_only","g1s_only"}
    if dataset == "wessels":
        required_scenarios.update(["matched_mixed","guide_primary","guide_swapped"])
    if set(predictions.scenario) != required_scenarios:
        raise ValueError("Missing or unregistered cross-panel scenario.")
    for (scenario, seed, input_half), group in predictions.groupby(["scenario","seed","input_half"], sort=False):
        h = side[input_half]
        t = 1-h
        seed_idx = list(inputs["seeds"]).index(seed)
        if set(group.truth_half) != {"AB"[t]}:
            raise ValueError("The hidden cell half disagrees with the measurement design.")
        pair_subset = comparable if (scenario.startswith("guide_") or scenario == "matched_mixed") else pair_ids
        ii = pair_ids.get_indexer(group.pair_id)
        jj = programs.get_indexer(group.panel_id)
        if min(ii.min(),jj.min()) < 0 or set(group.pair_id) != set(pair_subset) or len(group) != len(pair_subset)*30:
            raise ValueError("Incomplete coverage of pairs or hidden programs.")
        np.testing.assert_array_equal(group.development_fold, inputs["folds"][ii])
        np.testing.assert_allclose(group.scale, scales[jj], rtol=1e-10)
        a = targets.get_indexer(group.target_a)
        b = targets.get_indexer(group.target_b)
        if min(a.min(),b.min()) < 0:
            raise ValueError("Unknown single-target or parent.")
        np.testing.assert_allclose(group.addition, inputs["full_single"][a,jj] + inputs["full_single"][b,jj],
                                   atol=1e-10, rtol=1e-10)
        if scenario.startswith("guide_"):
            k = 0 if scenario == "guide_primary" else 1
            i = comparable.get_indexer(group.pair_id)
            truth = inputs["guide_double"][k,t,i,jj]
            count_a = inputs["guide_double_cells"][k,h,i]
            count_b = inputs["guide_double_cells"][k,t,i]
        else:
            truth = inputs["half_double"][seed_idx,t,ii,jj]
            count_a = inputs["half_double_cells"][seed_idx,h,ii]
            if scenario == "quarter_center":
                count_a = inputs["quarter_center_cells"][h,ii]
                if (count_a > inputs["half_double_cells"][seed_idx,h,ii]).any():
                    raise ValueError("The reduced-depth assay exceeded its source set.")
            count_b = inputs["half_double_cells"][seed_idx,t,ii]
        np.testing.assert_allclose(group.observed, truth, atol=1e-10, rtol=1e-10)
        np.testing.assert_array_equal(group.input_cells, count_a)
        np.testing.assert_array_equal(group.truth_cells, count_b)
    expected_primary = predictions.loc[predictions.scenario.eq("mixed")]
    if len(expected_primary) != n * 2 * len(inputs["seeds"]) * len(hidden):
        raise ValueError("Mixed-half predictions must include all ten partitions and directions.")
