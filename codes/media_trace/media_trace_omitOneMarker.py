import numpy as np


def omit_one_marker(markers, programs):
    """Remove one marker, renormalize the remaining weights and retest the original magnitude cutoffs."""
    views = ["pair_id", "program_id", "assignment", "guide_order", "parent_half"]
    terms = [*views, "rule", "readout"]
    fields = ["stable_gene_id", "wessels_symbol", "full_direction", "weight", "weighted_standardized"]
    data = markers[[*terms, *fields]].merge(programs[[*terms, "normalized_residual", "cutoff", "aligned_cutoff_ratio"]],
                                           on=terms, validate="many_to_one")
    weights = data.groupby(terms).weight.sum()
    if len(data) != len(markers) or not np.allclose(weights, 1) or not data.weight.between(0, 1, inclusive="neither").all():
        raise ValueError("All program views must match the complete frozen marker weights.")
    total = data.groupby(terms).weighted_standardized.transform("sum")
    np.testing.assert_allclose(total, data.normalized_residual, atol=1e-10, rtol=1e-10)
    sign = data.full_direction.map({"above": 1, "below": -1})
    residual = (total - data.weighted_standardized) / (1 - data.weight)
    data["ratio_after_omission"] = sign * residual / data.cutoff
    identity = [*views, "stable_gene_id", "wessels_symbol"]
    if not data.groupby(identity).size().eq(4).all():
        raise ValueError("Each marker omission requires all four additive rule and RNA readout combinations.")
    omitted = data.groupby(identity, as_index=False).agg(
        original_min_ratio=("aligned_cutoff_ratio", "min"), omission_min_ratio=("ratio_after_omission", "min"))
    omitted["original_pass"] = omitted.original_min_ratio.gt(1)
    omitted["omission_pass"] = omitted.omission_min_ratio.gt(1)
    omitted["decision_changed"] = omitted.original_pass.ne(omitted.omission_pass)
    return omitted
