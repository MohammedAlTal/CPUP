import numpy as np
import pandas as pd


def program_scale_forecasts(archive, pairs, markers, endpoints, offset=0.05):
    """Construct both nulls gene by gene and aggregate their matched log and CPM shifts."""
    genes = pd.Index(archive["stable_gene_ids"])
    targets = pd.Index(archive["single_conditions"])
    doubles = pd.Index(archive["double_conditions"])
    weights = markers.pivot(index="stable_gene_id", columns="program_id", values="weight").fillna(0)
    programs = endpoints.set_index("program_id", verify_integrity=True)
    if not genes.is_unique or set(genes) != set(weights.index) or set(programs.index) != set(weights.columns):
        raise ValueError("Archived markers must match the frozen program definitions.")
    weights = weights.loc[genes, programs.index].to_numpy()
    np.testing.assert_allclose(weights.sum(axis=0), 1)
    np.testing.assert_array_equal((weights > 0).sum(axis=0), programs.marker_count)
    if not targets.is_unique or not doubles.is_unique or set(doubles) != set(pairs.pair_id) or pairs.pair_id.duplicated().any():
        raise ValueError("Invalid marker-archive condition identities.")
    a = targets.get_indexer(pairs.target_a)
    b = targets.get_indexer(pairs.target_b)
    if (a < 0).any() or (b < 0).any():
        raise ValueError("Both parents must appear in the frozen single panel.")
    idx = doubles.get_indexer(pairs.pair_id)
    for prefix, n in [("single", len(targets)), ("double", len(doubles))]:
        for suffix in ("_cpm", "_ref_cpm"):
            value = archive[prefix + suffix]
            if value.shape != (n, len(genes)) or not np.isfinite(value).all() or (value < 0).any():
                raise ValueError("Invalid dimensions, negative or nonfinite marker CPM.")
    s, cs = archive["single_cpm"], archive["single_ref_cpm"]
    y, c = archive["double_cpm"][idx], archive["double_ref_cpm"][idx]
    single_log = np.log2(s + offset) - np.log2(cs + offset)
    single_delta = s - cs
    log_sum = single_log[a] + single_log[b]
    log_level = (c + offset) * np.exp2(log_sum) - offset
    linear_delta = single_delta[a] + single_delta[b]
    linear_level = c + linear_delta
    clipped_log = np.maximum(log_level, 0)
    clipped_linear = np.maximum(linear_level, 0)
    reference_log = np.log2(c + offset)
    table = pairs.merge(endpoints[["program_id", "endpoint_label", "role", "marker_count"]], how="cross")
    table = table.rename(columns={"marker_count": "n_markers"})
    log_scale = np.maximum(.05, np.sqrt(np.mean((single_log @ weights) ** 2, axis=0)))
    cpm_scale = np.sqrt(np.mean((single_delta @ weights) ** 2, axis=0))
    if (weights < 0).any() or not np.isfinite(cpm_scale).all() or (cpm_scale <= 0).any():
        raise ValueError("Frozen weights and single-CPM scales must support normalization.")
    table["log_scale"] = np.tile(log_scale, len(pairs))
    table["cpm_scale"] = np.tile(cpm_scale, len(pairs))
    for col, shift in {
        "observed_log": np.log2(y + offset) - reference_log, "observed_cpm": y - c,
        "log_null_log": np.log2(clipped_log + offset) - reference_log,
        "linear_null_log": np.log2(clipped_linear + offset) - reference_log,
        "log_null_cpm": clipped_log - c, "linear_null_cpm": clipped_linear - c,
        "unbounded_log_null_log": log_sum, "unbounded_log_null_cpm": log_level - c,
        "unbounded_linear_null_cpm": linear_delta,
    }.items():
        table[col] = (shift @ weights).ravel()
    membership = (weights > 0).astype(int)
    for name, level in [("log", log_level), ("linear", linear_level)]:
        table[f"negative_{name}_markers"] = ((level < 0).astype(int) @ membership).ravel()
    rows, cols = np.where((log_level < 0) | (linear_level < 0))
    primary_genes = membership[:, programs.role.eq("primary").to_numpy()].sum(axis=1) > 0
    boundary = pd.DataFrame({"pair_id": pairs.pair_id.to_numpy()[rows], "stable_gene_id": genes.to_numpy()[cols],
                             "in_primary": primary_genes[cols], "reference_cpm": c[rows, cols],
                             "linear_level_cpm": linear_level[rows, cols], "log_level_cpm": log_level[rows, cols]})
    return table, boundary
