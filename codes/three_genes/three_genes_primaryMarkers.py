import pandas as pd


def primary_markers(register):
    """Retain the 32 primary programs and their 749 unique genes from the shared freeze."""
    endpoints = pd.read_csv(register.with_name("endpoints.csv"))
    programs = endpoints.loc[endpoints.role.eq("primary"), "program_id"]
    members = pd.read_csv(register)
    primary = members.loc[members.program_id.isin(programs)].copy()
    if primary.program_id.nunique() != 32 or primary.stable_gene_id.nunique() != 749:
        raise ValueError("Primary RNA outcomes differ from the shared freeze.")
    return primary
