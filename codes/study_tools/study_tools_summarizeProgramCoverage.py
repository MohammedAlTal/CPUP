import pandas as pd


def summarize_program_coverage(marker_review: pd.DataFrame) -> pd.DataFrame:
    """Summarize feature coverage, expression thresholds and eligible markers for each program."""
    summaries = []
    for (program_id, program_name), rows in marker_review.groupby(
        ["program_id", "program_name"], sort=False
    ):
        eligible = rows.loc[rows["eligible"], "marker"]
        excluded = rows.loc[~rows["eligible"]]
        summaries.append({
            "program_id": program_id,
            "program_name": program_name,
            "proposed_markers": len(rows),
            "unique_feature_matches": int(rows["matched_feature_rows"].eq(1).sum()),
            "passing_expression_thresholds": int((rows["passes_detection"] & rows["passes_cpm"]).sum()),
            "eligible_markers": len(eligible),
            "eligible_genes": ", ".join(eligible),
            "excluded_genes_and_reasons": ", ".join(
                f"{row.marker} ({row.exclusion_reasons})" for row in excluded.itertuples()
            ),
            "meets_four_marker_minimum": len(eligible) >= 4,
        })
    return pd.DataFrame(summaries)
