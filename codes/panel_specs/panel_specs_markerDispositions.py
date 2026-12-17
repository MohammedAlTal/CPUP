import pandas as pd


def marker_dispositions(definition: dict, evidence: pd.DataFrame) -> pd.DataFrame:
    """Validate panel membership against baseline measurements and explain every candidate's role."""
    measurements = evidence.set_index("marker", verify_integrity=True)
    panels = definition["panels"]
    if len({panel["id"] for panel in panels}) != len(panels):
        raise ValueError("Panel IDs must be unique.")
    role_descriptions = {
        "primary": "Retained for the primary program score.",
        "exploratory": "Retained for a separately reported exploratory score.",
        "descriptive": "Retained for individual descriptive measurement.",
    }
    primary_markers = set()
    records = []
    for panel in panels:
        panel_id = panel["id"]
        role = panel["role"]
        candidates = panel["candidates"]
        members = panel["markers"]
        exclusions = panel["specificity_exclusions"]
        if role not in role_descriptions:
            raise ValueError(f"Unknown role for {panel_id}: {role}")
        if len(set(candidates)) != len(candidates) or len(set(members)) != len(members):
            raise ValueError(f"Duplicate marker in {panel_id}")
        if not set(exclusions).issubset(candidates) or not all(
            isinstance(reason, str) and reason.strip() for reason in exclusions.values()
        ):
            raise ValueError(f"Invalid biological exclusion for {panel_id}")
        missing = set(candidates).difference(measurements.index)
        if missing:
            raise ValueError(f"Missing evidence in {panel_id}: {sorted(missing)}")
        expected = set()
        for marker in candidates:
            row = measurements.loc[marker]
            reasons = []
            if not row["unique_feature"]:
                reasons.append("No unique GEO feature")
            if row["direct_screen_target"]:
                reasons.append("Direct screen target")
            if 1_000_000 * int(row["marker_umis"]) < int(row["total_s_library_umis"]):
                reasons.append("Below 1 pooled CPM")
            if 100 * int(row["detected"]) < 5 * int(row["n_s"]):
                reasons.append("Below 5% detection in S controls")
            if bool(row["eligible"]) != (not reasons):
                raise ValueError(f"Inconsistent eligibility for {marker}")
            if marker in exclusions:
                reasons.append(exclusions[marker])
            if not reasons:
                expected.add(marker)
            records.append({
                "panel_id": panel_id, "panel_name": panel["name"], "source_panel": panel["source_panel"],
                "panel_role": role, "marker": marker, **row.to_dict(),
                "assigned_role": "omitted" if reasons else role,
                "reason": " | ".join(reasons) if reasons else role_descriptions[role],
            })
        if set(members) != expected:
            raise ValueError(
                f"Panel {panel_id} disagrees with measured eligibility and biological exclusions. "
                f"Missing: {sorted(expected.difference(members))}. Extra: {sorted(set(members) - expected)}."
            )
        if role in {"primary", "exploratory"} and len(members) < 4:
            raise ValueError(f"Scored panel {panel_id} has fewer than four markers.")
        if role == "primary":
            overlap = primary_markers.intersection(members)
            if overlap:
                raise ValueError(f"Primary panel {panel_id} shares markers: {sorted(overlap)}")
            primary_markers.update(members)
    return pd.DataFrame.from_records(records)
