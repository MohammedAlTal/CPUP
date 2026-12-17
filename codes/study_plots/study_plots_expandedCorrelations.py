"""Reconstruct the original and expanded Norman program correlations from released scores."""
from itertools import combinations, product
from pathlib import Path

import numpy as np
import pandas as pd


INITIAL = ("glycolytic_enzymes", "g1s_replication", "erythroid_output", "mhci_loading")
MODULES = (
    ("oxphos_complex_I", "oxphos_complex_V"),
    ("ribosome_biogenesis_nucleolar", "translation_initiation_elongation"),
    ("unfolded_protein_response", "proteasome_core"),
)


def expanded_correlations(root):
    """Choose display edges on development RNA, then calculate held-out coefficients."""
    stats = Path(root) / "stats"
    pair_ids = ["target_a", "target_b"]
    extra = [node for module in MODULES for node in module]
    matrices = {}
    for split, expected_pairs, v1_path, other_path in [
        ("development", 104, "model_fixed/model_fixed_developmentPredictions.csv",
         "class_model/class_model_normanDevelopmentCommon.csv.gz"),
        ("test", 27, "model_tests/model_tests_predictionsAndOutcomes.csv",
         "class_model/class_model_normanHistoricalCommon.csv.gz"),
    ]:
        original = pd.read_csv(stats / v1_path)
        expanded = pd.read_csv(stats / other_path)
        expanded = expanded[expanded["family"].eq("anchor_only")]
        for kind, v1_column, expanded_column in [
            ("measured", "observed_shift", "observed"),
            ("predicted", "repeatability_blend", "ensemble"),
        ]:
            left = original.pivot(index=pair_ids, columns="panel_id", values=v1_column).sort_index()
            right = expanded.pivot(index=pair_ids, columns="panel_id", values=expanded_column).sort_index()
            if len(left) != expected_pairs or not left.index.equals(right.index):
                raise ValueError(f"The original and expanded pair sets disagree in {split}.")
            shared = left.columns.intersection(right.columns).sort_values()
            if set(left.columns) != set(INITIAL) or len(right.columns) != 32 or len(shared) != 2:
                raise ValueError(f"Unexpected program registry in {split}.")
            # Training refits differ across releases. Test overlap must reproduce the original ranks.
            if split == "test":
                np.testing.assert_allclose(left[shared], right[shared], atol=1e-10, rtol=0)
                np.testing.assert_array_equal(left[shared].rank(), right[shared].rank())
            scores = left.join(right.drop(columns=shared))
            if not np.isfinite(scores.to_numpy()).all() or scores.nunique().min() < 2:
                raise ValueError(f"Missing or constant {split} {kind} program scores.")
            matrices[split, kind] = scores

    development = matrices["development", "measured"]
    if not development.index.intersection(matrices["test", "measured"].index).empty:
        raise ValueError("Development and historical test pairs overlap.")
    development_rho = development.corr(method="spearman")
    selection = {frozenset(pair): "original four" for pair in combinations(INITIAL, 2)}
    selection.update({frozenset(pair): "within added module" for pair in MODULES})
    # Attach every extra node once. Spread bridges over all four original programs.
    candidates = []
    for assignment in product(INITIAL, repeat=len(extra)):
        if any(assignment.count(node) not in (1, 2) for node in INITIAL):
            continue
        if any(assignment[i] == assignment[i + 1] for i in range(0, len(extra), 2)):
            continue
        weight = sum(abs(development_rho.at[node, anchor]) for node, anchor in zip(extra, assignment))
        candidates.append((weight, assignment))
    _, assignment = max(candidates)
    for node, anchor in zip(extra, assignment):
        selection[frozenset((node, anchor))] = "development-selected bridge"

    measured = matrices["test", "measured"].corr(method="spearman")
    predicted = matrices["test", "predicted"].corr(method="spearman")
    reference = pd.read_csv(stats / "model_tests/model_tests_programRelationships.csv")
    for row in reference[reference.source.eq("repeatability_blend")].itertuples():
        np.testing.assert_allclose(
            [measured.at[row.program_a, row.program_b], predicted.at[row.program_a, row.program_b]],
            [row.measured_rho, row.spearman_rho], atol=1e-12, rtol=0,
        )

    rows = []
    for a, b in combinations(sorted(development.columns), 2):
        reason = selection.get(frozenset((a, b)), "")
        rows.append({
            "program_a": a, "program_b": b,
            "development_pairs": len(development), "development_measured_rho": development_rho.at[a, b],
            "test_pairs": len(matrices["test", "measured"]), "measured_rho": measured.at[a, b],
            "predicted_rho": predicted.at[a, b], "predicted_minus_measured": predicted.at[a, b] - measured.at[a, b],
            "both_nodes_in_figure": a in (*INITIAL, *extra) and b in (*INITIAL, *extra),
            "displayed": bool(reason), "display_reason": reason,
        })
    return pd.DataFrame(rows)
