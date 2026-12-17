import hashlib
import json

import numpy as np
import pandas as pd


def verify_shared_measurements(root):
    """Recompute both score matrices and split-half correlations using only the committed aggregates."""
    output = root / "results/shared_programs"
    defs = root / "results/shared_program_definitions"
    receipt = json.loads((output / "manifest.json").read_text())
    upstream = json.loads((defs / "manifest.json").read_text())
    if receipt["panel_review_sha256"] != upstream["output_sha256"]["panel-review.csv"]:
        raise ValueError("The eligibility release and measured release disagree.")
    for path, sha in [(output / filename, value) for filename, value in receipt["output_sha256"].items()] + [
            (defs / "panel-review.csv", receipt["panel_review_sha256"]),
            (output / "control-gene-qc.csv", upstream["input_sha256"]["control_qc"])]:
        if hashlib.sha256(path.read_bytes()).hexdigest() != sha:
            raise ValueError(f"Checksum mismatch for {path}.")
    panels = pd.read_csv(defs / "panel-review.csv", keep_default_na=False)
    qc = pd.read_csv(output / "technical-review.csv").set_index(["dataset", "program_id"])
    review = pd.read_csv(output / "review-table.csv").set_index("program_id")
    weights = pd.read_csv(output / "marker-program-weights.csv", index_col="gene")
    retained = panels.loc[panels.eligible_for_scoring, "program_id"]
    excluded = panels.loc[~panels.eligible_for_scoring, "program_id"]
    np.testing.assert_allclose(weights[retained].sum(axis=0), 1, atol=2e-12, rtol=0)
    if not weights[excluded].isna().all().all() or (weights[retained] < 0).any().any():
        raise ValueError("Marker weighting contradicts panel eligibility.")
    results = {}
    for name in receipt["screens"]:
        scores = pd.read_csv(output / f"{name}-single-scores.csv", index_col="target")
        genes = pd.read_csv(output / f"{name}-marker-shifts.csv.gz", index_col="target")
        np.testing.assert_allclose(scores[retained].to_numpy(), genes.to_numpy() @ weights.loc[genes.columns, retained].to_numpy(),
                                   atol=2e-12, rtol=0)
        halves = pd.read_csv(output / f"{name}-half-scores.csv.gz")
        ranks = halves.groupby(["program_id", "seed"])[["score_a", "score_b"]].rank()
        ranks = ranks.join(halves[["program_id", "seed"]]).groupby(["program_id", "seed"])
        repeat = ranks.apply(lambda g: g.score_a.corr(g.score_b), include_groups=False)
        if (list(scores.columns) != panels.program_id.tolist() or not scores.index.equals(genes.index)
                or scores.shape != (receipt["screens"][name]["target_conditions"], len(panels))
                or not scores.index.is_unique):
            raise ValueError(f"Unexpected matrix dimensions for {name}.")
        for p in panels.itertuples():
            if p.eligible_for_scoring:
                expected = genes[p.eligible_markers.split("|")].mean(axis=1)
                np.testing.assert_allclose(scores[p.program_id], expected, atol=2e-12, rtol=0)
                ref = qc.loc[(name, p.program_id), "median_half_rho"]
                np.testing.assert_allclose(repeat.loc[p.program_id].median(), ref, atol=2e-12, rtol=0)
                np.testing.assert_allclose(review.at[p.program_id, f"{name}_median_half_rho"], ref,
                                           atol=2e-12, rtol=0)
            elif scores[p.program_id].notna().any() or p.program_id in set(halves.program_id):
                raise ValueError(f"Unexpected measured score for an ineligible program in {name}.")
        n_scored = int(panels.eligible_for_scoring.sum())
        expected_halves = len(scores) * n_scored * 10
        if (len(halves) != expected_halves or halves.duplicated(["program_id", "seed", "target"]).any()
                or set(halves.seed) != set(range(4500, 4510))):
            raise ValueError(f"Unbalanced half-score records for {name}.")
        results[name] = {"targets": len(scores), "programs_reviewed": len(panels), "programs_scored": n_scored,
                         "scores_recomputed": len(scores)*n_scored, "split_half_rows_verified": expected_halves}
    return pd.DataFrame.from_dict(results, orient="index").rename_axis("dataset")
