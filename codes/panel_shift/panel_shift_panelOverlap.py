"""Describe mathematical overlap in every pair of shared program definitions."""
from itertools import combinations


def panel_overlap(panels: list[dict]) -> list[dict]:
    """Report shared and exclusive markers for all scorable and non-scorable program pairs."""
    rows = []
    for left, right in combinations(panels, 2):
        a = set(left["eligible_markers"].split("|")) - {""}
        b = set(right["eligible_markers"].split("|")) - {""}
        shared = a & b
        rows.append({"program_a": left["program_id"], "program_b": right["program_id"],
                     "eligible_pair": left["eligible_for_scoring"] and right["eligible_for_scoring"],
                     "n_shared": len(shared), "n_a_only": len(a - b), "n_b_only": len(b - a),
                     "jaccard": len(shared) / len(a | b) if a | b else "",
                     "disjoint_marker_test_available": min(len(a - b), len(b - a)) >= 4,
                     "shared_genes": "|".join(sorted(shared))})
    return rows
