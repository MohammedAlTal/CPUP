"""Apply control-based eligibility to matched manual definitions and make an audit trail."""
from collections import defaultdict
from .gene_decision import gene_decision

MINIMUM_MARKERS = 4


def align_review(definitions: list[dict], gene_qc: list[dict], annotations: list[dict]) -> tuple[list, list]:
    """Join independent QC by exact symbol and retain one outcome-blind definition for both screens."""
    biology = {r["program_id"]: r for r in annotations}
    ids = [r["program_id"] for r in definitions]
    if len(set(ids)) != len(ids) or len(biology) != len(annotations) or set(ids) != set(biology):
        raise ValueError("Manual biology annotations and shared program IDs must match one to one")
    controls = defaultdict(dict)
    for q in gene_qc:
        if q["dataset"] not in {"norman", "wessels"} or q["dataset"] in controls[q["gene"]]:
            raise ValueError(f"Unexpected or duplicate gene QC row: {q['dataset']} {q['gene']}")
        controls[q["gene"]][q["dataset"]] = q
    panels, audit = [], []
    for row in definitions:
        program = row["program_id"]
        norman = set(row["norman_source_markers"].split("|"))
        wessels = set(row["wessels_source_markers"].split("|"))
        candidates = norman & wessels
        if set(row["shared_markers"].split("|")) != candidates:
            raise ValueError(f"Declared intersection diverges for {program}")
        gene_flags = set((row["norman_legacy_gene_flags"] + "|" + row["wessels_legacy_gene_flags"]).split("|")) - {""}
        kept, removed = [], []
        for gene in sorted(norman | wessels):
            if gene in candidates:
                if set(controls[gene]) != {"norman", "wessels"}:
                    raise ValueError(f"Missing two-screen QC for {gene}")
                failed = gene_decision(controls[gene])
                (removed if failed else kept).append(gene)
            else:
                failed = "absent_from_wessels_definition" if gene in norman else "absent_from_norman_definition"
            audit.append({"program_id": program, "gene": gene, "in_norman_definition": gene in norman,
                          "in_wessels_definition": gene in wessels, "in_intersection": gene in candidates,
                          "retained_marker": not bool(failed), "exclusion_reason": failed,
                          "legacy_gene_warning": gene in gene_flags})
        meta = biology[program]
        scorable = len(kept) >= MINIMUM_MARKERS
        cautions = []
        if meta["review_priority"] == "priority":
            cautions.append("readout interpretation")
        if set(kept) & gene_flags:
            cautions.append("retained source-flagged marker")
        if len(kept) <= MINIMUM_MARKERS:
            cautions.append("at or below marker minimum")
        if len(candidates) / max(len(norman), len(wessels)) < 0.7:
            cautions.append("intersection <70% of larger source list")
        if len(kept) < len(candidates) * 0.7:
            cautions.append("control gate retains <70% of shared list")
        panels.append({"program_id": program, "program_name": row["program_name"], "domain": meta["domain"],
                       "readout": meta["readout"], "norman_source_n": len(norman), "wessels_source_n": len(wessels),
                       "identical_source_sets": norman == wessels, "shared_candidate_n": len(candidates),
                       "n_eligible": len(kept), "eligible_for_scoring": scorable,
                       "measurement_status": "pass" if scorable else "insufficient markers",
                       "measurement_reason": f"{len(kept)} of {len(candidates)} shared markers pass both S-control gates; requires ≥{MINIMUM_MARKERS}",
                       "curation_priority": "priority" if cautions else "routine",
                       "curation_reason": " | ".join(cautions) or "routine marker review",
                       "interpretation": meta["interpretation"], "eligible_markers": "|".join(kept),
                       "excluded_shared_markers": "|".join(removed),
                       "retained_source_flagged_genes": "|".join(sorted(gene_flags & set(kept)))})
    return panels, audit
