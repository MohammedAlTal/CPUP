import hashlib
import json

import numpy as np
import pandas as pd


def check_reference(root, markers, predictions, singles):
    """Reproduce earlier target scores and retained legacy endpoints with identical marker lists."""
    shared = root / "results/shared_programs"
    receipt = json.loads((shared / "manifest.json").read_text())
    for name in ["norman-single-scores.csv", "review-table.csv"]:
        if hashlib.sha256((shared / name).read_bytes()).hexdigest() != receipt["output_sha256"][name]:
            raise ValueError(f"Unexpected reviewed single-program input {name}.")
    shared_reference = pd.read_csv(shared / "norman-single-scores.csv", index_col=0)
    review = pd.read_csv(shared / "review-table.csv", keep_default_na=False).set_index("program_id")
    previous_v1 = json.loads((root / "data/program-panels/k562-review-v1/panels.json").read_text())["panels"]
    previous_genes = {p["id"]: set(p["markers"]) for p in previous_v1 if p["role"] == "primary"}
    archive = root / "results/development_ridge/oof-predictions.csv"
    if hashlib.sha256(archive.read_bytes()).hexdigest() != "64ac3537ae3eeba391bab9ab7cf7aa07f874c8fd828cbf610a8c5f3633426deb":
        raise ValueError("Archived development predictions differ from the earlier ridge release.")
    old = pd.read_csv(archive).set_index(["panel_id", "target_a", "target_b"]).sort_index()
    errors, measurements = {}, {}
    for program in singles.columns:
        ids = set(markers.loc[markers.program_id.eq(program), "norman_symbol"])
        if program in review.index and ids == set(review.loc[program, "eligible_markers"].split("|")):
            actual = singles[program].loc[shared_reference.index]
            reference = shared_reference[program]
            np.testing.assert_allclose(actual, reference, atol=1e-10, rtol=0)
            measurements[program] = float(np.abs(actual - reference).max())
        if ids != previous_genes.get(program):
            continue
        current = predictions.query("model == 'sum_difference_product' and program_id == @program").set_index(
            ["target_a", "target_b"]).sort_index()
        baseline = old.loc[program].loc[current.index]
        actual = current[["parent_a", "parent_b", "observed", "predicted"]].multiply(current.scale, axis=0)
        expected = baseline[["single_a_score", "single_b_score", "observed_shift", "ridge_score"]]
        np.testing.assert_allclose(actual, expected, atol=1e-9, rtol=0)
        errors[program] = float(np.abs(actual.to_numpy() - expected.to_numpy()).max())
    return {"same_marker_legacy_double_and_full_ridge_max_native_difference": errors,
            "same_marker_shared_single_max_native_difference": measurements}
