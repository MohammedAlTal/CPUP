from hashlib import sha256

import numpy as np
import pandas as pd

from .score_guide_mask import score_guide_mask


def fixed_truth_views(cells, counts, weights, pair_ids):
    """Match input depth and truth cells while varying the physical-guide composition of the measured panels."""
    first = cells.half_a.to_numpy()
    treat = cells.condition_role.eq("development").to_numpy()
    order = cells.order.to_numpy()
    barcode = cells.barcode.to_numpy()
    priority = np.array([sha256(("guide-panel-4500|" + value).encode()).digest() for value in barcode], dtype="S32")
    # Preserve the source row order rather than using a random generator that depends on group traversal.
    blocks = [np.flatnonzero(treat & cells.condition.eq(pair).to_numpy()) for pair in pair_ids]
    n = len(pair_ids)
    measured = np.empty((2, 2, 2, n, 2, 2))
    truth = np.empty((2, 2, n, 30))
    input_cells = np.zeros((2, 2, n), dtype=int)
    truth_cells = np.zeros_like(input_cells)
    records = []
    for assignment in range(2):
        for side, half in enumerate([first, ~first]):
            assay_order = 1 + (side ^ assignment)
            truth_order = 3 - assay_order
            target = ~half & ((treat & (order == truth_order)) | ~treat)
            mixed, strict = (half & ~treat).copy(), (half & ~treat).copy()
            for i, (pair, indices) in enumerate(zip(pair_ids, blocks)):
                available = indices[half[indices]]
                opp = available[order[available] == assay_order]
                same = available[order[available] == truth_order]
                opp = opp[np.argsort(priority[opp], kind="stable")]
                same = same[np.argsort(priority[same], kind="stable")]
                k = min(len(opp)//2, len(same))
                if k < 1:
                    raise ValueError(f"No balanced input assay is possible for {pair}.")
                mixed[opp[:k]], mixed[same[:k]], strict[opp[:2*k]] = True, True, True
                input_cells[assignment, side, i] = 2*k
                truth_cells[assignment, 1-side, i] = target[indices].sum()
                sets = [indices[mask[indices]] for mask in [mixed, strict, target]]
                if (np.sum(order[sets[0]] == truth_order) != k or np.sum(order[sets[1]] == truth_order)
                        or len(np.intersect1d(sets[0], sets[1])) != k or len(sets[0]) != 2*k or len(sets[1]) != 2*k):
                    raise ValueError("Unequal input depths or wrong physical guide mixtures.")
                records.append(dict(pair_id=pair, assignment=["primary", "swapped"][assignment],
                                    measured_half="AB"[side], measured_opposite_order=assay_order,
                                    truth_order=truth_order, truth_half="BA"[side], same_guide_available=len(same),
                                    opposite_guide_available=len(opp), cells_each_input=2*k, cells_shared=k,
                                    truth_cells=len(sets[2]), **{name+"_barcode_sha256":
                                        sha256("".join(sorted(b+"\n" for b in barcode[rows])).encode()).hexdigest()
                                        for name, rows in zip(["mixed", "strict", "truth"], sets)}))
            if (target & (mixed | strict)).any():
                raise ValueError("A cell or control leaked from the fixed truth into a measured panel.")
            truth[assignment, 1-side] = score_guide_mask(cells, counts, weights.iloc[:, 4:], target, pair_ids)
            for composition, keep in enumerate([mixed, strict]):
                measured[assignment, side, composition] = score_guide_mask(
                    cells, counts, weights.iloc[:, :4], keep, pair_ids).reshape(n, 2, 2)
    return dict(fixed_measured=measured, fixed_truth=truth, fixed_input_cells=input_cells, fixed_truth_cells=truth_cells,
                compositions=np.array(["mixed", "strict"])), pd.DataFrame(records)
