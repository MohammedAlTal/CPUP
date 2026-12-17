import numpy as np


def fixed_truth_design(design, inputs):
    """Match equal-depth input compositions to the same reserved cells and disjoint control reference."""
    np.testing.assert_array_equal(inputs["hidden_programs"], design["hidden"])
    measured, truth = inputs["fixed_measured"], inputs["fixed_truth"]
    n_pairs = len(inputs["pair_ids"])
    if (measured.shape != (2, 2, 2, n_pairs, 2, 2) or truth.shape != (2, 2, n_pairs, 30)
            or not np.isfinite(measured).all() or not np.isfinite(truth).all()):
        raise ValueError("Invalid fixed-truth or equal-depth assay measurements.")
    for key in ["fixed_input_cells", "fixed_truth_cells"]:
        if inputs[key].shape != (2, 2, n_pairs) or inputs[key].min() < 1:
            raise ValueError("Missing scoring or measurement cells.")
    names = [f"fixed_{comp}_{order}" for order in ("primary", "swapped") for comp in ("mixed", "opposite")]
    scored = measured.transpose(0,2,1,3,4,5).reshape(4,2,n_pairs,2,2) / design["assay_scale"]
    target = np.repeat(truth, 2, axis=0) / design["scale"]
    updated = {**design, "measured": scored, "truth": target}
    fixed = {**inputs, "scenarios": names, "input_cells": np.repeat(inputs["fixed_input_cells"],2,axis=0),
             "truth_cells": np.repeat(inputs["fixed_truth_cells"],2,axis=0)}
    return updated, fixed
