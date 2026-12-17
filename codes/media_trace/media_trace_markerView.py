import numpy as np
import pandas as pd

from ..program_ablation.matched_cpm import matched_cpm


def marker_view(lanes, cells, selected, genes, markers, events, assignment, guide_order, parent_half):
    """Decompose each program departure into the signed observed-minus-expected RNA of its weighted markers."""
    rows = []
    s, cs = matched_cpm(lanes, genes, "single", "S_control")
    y, cd = matched_cpm(lanes, genes, "development", "D_control")
    umi = lanes.groupby("condition")[genes].sum()
    sizes = cells.loc[selected].groupby("condition").size()
    for event in events.itertuples():
        a, b = event.pair_id.split("+")
        membership = markers.loc[markers.program_id.eq(event.program_id)].sort_values("stable_gene_id")
        ids = membership.stable_gene_id
        actual, reference = y.loc[event.pair_id, ids].to_numpy(), cd.loc[event.pair_id, ids].to_numpy()
        sa, ra = s.loc[a, ids].to_numpy(), cs.loc[a, ids].to_numpy()
        sb, rb = s.loc[b, ids].to_numpy(), cs.loc[b, ids].to_numpy()
        nulls = {"log": (reference + .05) * ((sa+.05)/(ra+.05)) * ((sb+.05)/(rb+.05)) - .05,
                 "linear": reference + (sa - ra) + (sb - rb)}
        base = membership[["stable_gene_id", "wessels_symbol", "weight"]].copy()
        base = base.assign(pair_id=event.pair_id, program_id=event.program_id, full_direction=event.full_direction,
                           assignment=assignment, guide_order=guide_order, parent_half=parent_half,
                           double_cells=sizes[event.pair_id], single_a_cells=sizes[a], single_b_cells=sizes[b],
                           double_umi=umi.loc[event.pair_id, ids].to_numpy(), single_a_umi=umi.loc[a, ids].to_numpy(),
                           single_b_umi=umi.loc[b, ids].to_numpy(), observed_cpm=actual, double_reference_cpm=reference,
                           single_a_cpm=sa, single_a_reference_cpm=ra, single_b_cpm=sb, single_b_reference_cpm=rb)
        for rule, unbounded in nulls.items():
            expected = np.maximum(0, unbounded)
            for readout, residual in (("cpm", actual - expected), ("log", np.log2(actual + .05) - np.log2(expected + .05))):
                scale = getattr(event, readout + "_scale")
                cutoff = getattr(event, rule + "_on_" + readout + "_cutoff")
                observed_shift = actual - reference if readout == "cpm" else np.log2((actual + .05) / (reference + .05))
                part = base.assign(rule=rule, readout=readout, expected_cpm=expected, clipped=unbounded < 0,
                                   marker_residual=residual, weighted_native=base.weight * residual,
                                   weighted_standardized=base.weight * residual / scale,
                                   weighted_observed_shift=base.weight * observed_shift,
                                   weighted_expected_shift=base.weight * (observed_shift - residual),
                                   scale=scale, cutoff=cutoff)
                rows.append(part)
    return pd.concat(rows, ignore_index=True)
