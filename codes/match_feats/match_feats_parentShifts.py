import numpy as np


def parent_shifts(cache):
    """Convert full and complementary integer pools to the frozen lane-matched log2 RNA shifts."""
    case, reference, lane_case, lane_reference = [cache[key] for key in
            ("case_counts", "control_counts", "target_lane_umis", "control_lane_umis")]
    result = np.empty((21, case.shape[1], case.shape[2]), dtype=np.float64)
    for view in range(21):
        index = (view + 1) // 2
        values = [x[index] for x in (case, reference, lane_case, lane_reference)]
        if view and view % 2 == 0:
            values = [x[0] - v for x, v in zip((case, reference, lane_case, lane_reference), values)]
        case_counts, ref_counts, target_lane, ref_lane = values
        total = target_lane.sum(axis=1)[:, None]
        if (total == 0).any() or (ref_lane == 0).any():
            raise ValueError("A required single or S-control lane pool is empty.")
        actual = case_counts * (1e6 / total)
        expected = (target_lane / total) @ (ref_counts * (1e6 / ref_lane[:, None]))
        result[view] = np.log2(actual + .05) - np.log2(expected + .05)
    return result
