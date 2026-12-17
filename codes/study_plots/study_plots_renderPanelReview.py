import pandas as pd


def render_panel_review(
    marker_review: pd.DataFrame,
    program_summary: pd.DataFrame,
    control_pools: pd.Series,
) -> str:
    """Render the program decisions and supporting marker measurements into a review table."""
    pool_sizes = control_pools.value_counts().reindex(["S", "D", "T"], fill_value=0)
    s_cells = int(pool_sizes["S"])
    if not marker_review["s_cells"].eq(s_cells).all():
        raise ValueError("The reported S-pool size differs from the marker count denominator")
    total_umis = int(marker_review["s_library_umis"].iloc[0])
    sufficiently_covered = int(program_summary["meets_four_marker_minimum"].sum())
    lines = [
        "# K562 marker panel review",
        "",
        f"**{sufficiently_covered} of {len(program_summary)} candidate programs meet the "
        "proposed minimum of four eligible markers.** The panel is provisional. "
        "Chunni and Mohammed can use the exclusions below to review the meaning of each remaining signature.",
        "",
        f"The S reference contains **{s_cells:,} control cells** and **{total_umis:,} "
        "transcriptome-wide UMIs**. Eligibility requires an exact, unique feature match, "
        "at least 1 pooled CPM, detection in at least 5% of S cells, and a marker outside "
        "the set of screen targets. Decisions use unrounded measurements.",
        "",
        "| Dictionary ID | Program | Unique matches / listed | Pass both expression cutoffs¹ | Eligible / listed | Eligible genes | Excluded genes and reasons |",
        "|---|---|---:|---:|---:|---|---|",
    ]
    for row in program_summary.itertuples(index=False):
        lines.append(
            f"| {row.program_id} | {row.program_name} | {row.unique_feature_matches}/{row.proposed_markers} "
            f"| {row.passing_expression_thresholds} | {row.eligible_markers}/{row.proposed_markers} "
            f"| {row.eligible_genes or '—'} | {row.excluded_genes_and_reasons or '—'} |"
        )
    lines.extend([
        "",
        "¹ Counts every uniquely matched marker that passes CPM and detection, including direct targets. "
        "The eligible count also applies the screen-target exclusion. Program names and IDs follow "
        "the atlas’s `PROGRAMS_K562` dictionary.",
        "",
        "## Marker measurements",
        "",
        "Detection is the number of S cells with at least one UMI for that marker, divided by all S cells. "
        "Pooled CPM is one million times the marker's total UMIs in S divided by all transcriptome UMIs "
        "in the same cells. A dash denotes an unavailable measurement. Each exclusion lists every failed rule.",
        "",
        "| ID | Marker | Marker UMIs | Detected S cells | Detection (%) | Pooled CPM | Proposed decision |",
        "|---|---|---:|---:|---:|---:|---|",
    ])
    for row in marker_review.itertuples(index=False):
        if pd.isna(row.marker_umis):
            measurement = "— | — | — | —"
        else:
            measurement = (f"{row.marker_umis:,} | {row.detected_cells:,}/{s_cells:,} "
                           f"| {row.detection_percent:.2f} | {row.pooled_cpm:.2f}")
        decision = "Eligible" if row.eligible else f"Exclude ({row.exclusion_reasons})"
        lines.append(f"| {row.program_id} | {row.marker} | {measurement} | {decision} |")
    lines.extend([
        "",
        "## Cohort and interpretation",
        "",
        "The source is the original filtered K562 CRISPRa experiment (GSE133344). The analysis uses "
        "positive-library control singlets with good guide coverage from three non-targeting constructs "
        "(`NegCtrl0_NegCtrl0`, `NegCtrl10_NegCtrl0`, and `NegCtrl11_NegCtrl0`). "
        f"The {int(pool_sizes.sum()):,} accepted reference cells were assigned within lane and construct "
        f"to S ({s_cells:,}), D ({int(pool_sizes['D']):,}), or T ({int(pool_sizes['T']):,}). "
        "This marker audit uses S only. [GEO source files](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE133nnn/GSE133344/suppl/)",
        "",
        "The measurements establish baseline transcript detectability. During review, consider whether "
        "the eligible markers still describe the named program and whether opposing marker directions "
        "could cancel in an average. Document any membership change before examining paired responses.",
        "",
        "[Program summary CSV](program_coverage.csv) · [Marker measurements CSV](marker_coverage.csv)",
    ])
    return "\n".join(lines) + "\n"
