import numpy as np
import pandas as pd


def marker_eligible(marker_csv, hidden_ids):
    """Allow an unordered program pair only when the retained gene IDs are disjoint."""
    hidden = pd.Index(hidden_ids)
    if not hidden.is_unique or hidden.hasnans:
        raise ValueError("Hidden program names must be unique and known.")
    columns = ["program_id", "stable_gene_id", "panel_role", "scoring_weight"]
    design = pd.read_csv(marker_csv, usecols=columns)
    design = design.loc[design.panel_role.eq("hidden") & design.scoring_weight.gt(0)]
    if set(design.program_id) != set(hidden):
        raise ValueError("Expected all hidden programs in the measured-panel marker freeze.")
    groups = design.groupby("program_id").stable_gene_id.agg(set)
    memberships = [groups.loc[p] for p in hidden]
    if any(len(genes) < 4 for genes in memberships):
        raise ValueError("An outcome has fewer than four retained markers.")
    return np.array([[left.isdisjoint(right) for right in memberships] for left in memberships])
