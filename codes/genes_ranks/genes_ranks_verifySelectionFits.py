"""Check the frozen gene lists and replay sample predictions with independent sklearn fits."""
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from .reconstruct_center_pool import reconstruct_center_pool


def verify_selection_fits(root, fit_dir, screen="norman"):
    """Recover marker ranks from counts and compare both selectors in sparse and dense holdouts."""
    root, fit_dir = Path(root), Path(fit_dir)
    if screen not in ("norman", "wessels"):
        raise ValueError("Expected the Norman or Wessels development experiment.")
    with np.load(root / f"results/random_family_inputs/{screen}.npz") as data:
        gene_ids, target_ids = data["genes"], data["targets"]
        observed, controls = data["case_counts"][0], data["control_counts"][0]
        lanes, control_umis = data["target_lane_umis"][0], data["control_lane_umis"][0]
    np.testing.assert_array_equal(gene_ids, np.unique(gene_ids))
    totals = lanes.sum(axis=1, keepdims=True)
    observed_cpm = observed * (1e6 / totals)
    control_cpm = (lanes / totals) @ (controls * (1e6 / control_umis[:, None]))
    shifts = np.log2(observed_cpm + .05) - np.log2(control_cpm + .05)
    with np.load(root / f"results/family_inputs/{screen}.npz") as data:
        np.testing.assert_array_equal(data["targets"], target_ids)
        a, b = data["target_a"], data["target_b"]
        single_rna, double_rna = data["full_anchor"], data["dev_anchor"]
        source_folds, programs = data["folds"], data["anchor_ids"]
    indices = pd.Index(target_ids)
    ai, bi = indices.get_indexer(a), indices.get_indexer(b)
    center_path = root / "results/target_holdout/memberships.csv.gz" if screen == "norman" else fit_dir / "center-markers.csv.gz"
    center_rows = pd.read_csv(center_path).dropna(subset=["held_target"])
    selected_rows = pd.read_csv(fit_dir / "variance-markers.csv.gz")
    overlap = pd.read_csv(fit_dir / "fold-overlap.csv").set_index("held_target")
    with np.load(fit_dir / "selection-errors.npz") as stored:
        held = stored["held_target"]
        cases = pd.DataFrame({"a": stored["target_a"], "b": stored["target_b"], "held": held})
        pair_count, target_count = (104, 70) if screen == "norman" else (136, 24)
        assert len(cases) == 2 * pair_count and len(cases.groupby(["a", "b"])) == pair_count
        assert cases.groupby(["a", "b"]).size().eq(2).all() and ((cases.held == cases.a) | (cases.held == cases.b)).all()
        assert cases.drop_duplicates().shape[0] == len(cases) and set(held) == set(a) | set(b)
        counts = cases.held.value_counts().sort_index()
        assert len(counts) == target_count and min(ai.min(), bi.min()) >= 0
        sample_targets = {counts.idxmin(), counts.idxmax()}
        np.testing.assert_array_equal(stored["draws"], np.arange(1, 500))
        np.testing.assert_array_equal(stored["programs"], programs)
        saved_folds = stored["development_fold"]
        errors = {key: stored[key] for key in ("variance_losses", "center_losses")}
    largest_error = 0.
    checked = 0
    genes = pd.Index(gene_ids)
    assert set(selected_rows.held_target) == set(center_rows.held_target) == set(overlap.index) == set(held)
    for held_target, rows in selected_rows.groupby("held_target"):
        keep_single = target_ids != held_target
        variances = shifts[keep_single].var(axis=0)
        rank = pd.Series(variances, index=gene_ids).sort_index().sort_values(ascending=False, kind="stable")
        ranking = genes.get_indexer(rank.index)
        var_indices = ranking[:70]
        rows = rows.sort_values("marker_rank")
        np.testing.assert_array_equal(rows.stable_gene_id, rank.index[:70])
        np.testing.assert_allclose(rows.single_shift_variance, rank.iloc[:70], rtol=1e-12)
        center_genes = center_rows.loc[center_rows.held_target.eq(held_target), "gene_index"].to_numpy()
        np.testing.assert_array_equal(reconstruct_center_pool(shifts[keep_single], gene_ids, ranking),
                                      np.sort(center_genes))
        assert len(np.unique(center_genes)) == len(np.unique(var_indices)) == 70
        np.testing.assert_array_equal(rows.also_center, np.isin(var_indices, center_genes))
        assert rows.also_center.sum() == overlap.loc[held_target, "n_shared"]
        train = (a != held_target) & (b != held_target)
        test_cases = cases.loc[held == held_target]
        np.testing.assert_array_equal(test_cases[["a", "b"]], np.column_stack([a[~train], b[~train]]))
        np.testing.assert_array_equal(saved_folds[held == held_target], source_folds[~train])
        assert train.sum() == overlap.loc[held_target, "n_training_pairs"]
        assert keep_single.sum() == overlap.loc[held_target, "n_training_singles"]
        train_parents = np.union1d(ai[train], bi[train])
        assert held_target not in target_ids[train_parents]
        if held_target not in sample_targets:
            continue
        scale = np.sqrt(np.mean(single_rna[keep_single] ** 2, axis=0)).clip(.05)
        rna = single_rna / scale
        for draw in (1, 271, 499):
            priority = np.random.default_rng([4480, 20261216, draw]).permutation(len(gene_ids))
            for key, pool in (("variance_losses", var_indices), ("center_losses", center_genes)):
                blocks = pool[np.argsort(priority[pool])].reshape(7, 10)
                scores = shifts[:, blocks].mean(axis=-1)
                standardized = StandardScaler().fit(scores[train_parents]).transform(scores)
                pca = PCA(n_components=3, svd_solver="full").fit(standardized[train_parents])
                pcs = pca.transform(standardized) * np.sqrt(len(train_parents)) / pca.singular_values_
                pc_features = np.stack([pcs[ai] + pcs[bi], np.abs(pcs[ai] - pcs[bi]), pcs[ai] * pcs[bi]], axis=-1)
                for j in range(rna.shape[1]):
                    left, right = rna[ai, j], rna[bi, j]
                    add = left + right
                    x = np.column_stack([add, np.abs(left - right), left * right, pc_features.reshape(len(a), 9)])
                    x = StandardScaler().fit(x[train]).transform(x)
                    response = double_rna[:, j] / scale[j]
                    reg = Ridge(alpha=.1 * train.sum(), solver="svd").fit(x[train], response[train] - add[train])
                    forecast = add[~train] + reg.predict(x[~train])
                    loss = np.abs(response[~train] - forecast)
                    previous = errors[key][draw - 1, held == held_target, j]
                    np.testing.assert_allclose(loss, previous, rtol=1e-9, atol=1e-10)
                    largest_error = max(largest_error, np.max(np.abs(loss - previous)))
                    checked += len(loss)
    return {"checked_marker_lists": int(selected_rows.held_target.nunique()), "checked_errors": checked,
            "sampled_targets": sorted(sample_targets), "largest_absolute_discrepancy": float(largest_error)}
