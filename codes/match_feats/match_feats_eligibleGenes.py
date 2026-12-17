import pandas as pd


def eligible_genes(root, screen):
    """Retain eligible, non-target genes absent from all 32 registered outcome panels."""
    inputs = root / "results/family_inputs"
    qc = pd.read_csv(inputs / "control-genes.csv")
    members = pd.read_csv(inputs / f"{screen}-memberships.csv")
    anchors = members.loc[members.role.eq("anchor"), "stable_gene_id"]
    use = qc.eligible & ~qc.perturbation_target & ~qc.stable_gene_id.isin(anchors)
    genes = qc.loc[use].set_index("stable_gene_id").sort_index()
    if not genes.index.is_unique or genes.empty:
        raise ValueError("Expected a unique, nonempty control-qualified gene universe.")
    return genes
