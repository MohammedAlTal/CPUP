import pandas as pd


def panel_register(root, qc, nmf):
    """Apply the two-screen gate to registry rows and remove held-out outcome genes for common-task inputs."""
    catalog = pd.read_csv(root / "data/csv/ALL_panels_validated.csv",
                          usecols=["dataset", "family", "program", "genes"])
    catalog = catalog[catalog.dataset.isin(["norman", "wessels"])].copy()
    if catalog.duplicated(["dataset", "program"]).any() or len(nmf) != 20:
        raise ValueError("The panel inventory or number of S-control NMF factors changed.")
    updated = nmf.set_index(["dataset", "family", "program"], verify_integrity=True)
    d = catalog.family.eq("D_nmf")
    if set(updated.index) != set(catalog.loc[d, ["dataset", "family", "program"]].itertuples(index=False, name=None)):
        raise ValueError("Each supplied NMF factor requires one separately refitted control-only factor.")
    anchors = pd.read_csv(root / "results/shared_panel_freeze/endpoints.csv").query("role == 'primary'")
    truth = pd.read_csv(root / "results/shared_panel_freeze/markers.csv").query("program_id in @anchors.program_id")
    anchor_genes = set(truth.stable_gene_id)
    if len(anchor_genes) != 749 or not anchor_genes.issubset(set(qc.loc[qc.eligible, "stable_gene_id"])):
        raise ValueError("The shared gene or primary program gate differs from the freeze.")
    records, members = [], []
    for name, group in catalog.groupby("dataset", sort=True):
        mapped = qc.loc[qc.eligible].set_index(name + "_symbol").stable_gene_id
        for row in group.itertuples():
            old = set(row.genes.split(";"))
            original_kept = {mapped[gene] for gene in old if gene in mapped}
            key = (name, row.family, row.program)
            replacement = row.family == "D_nmf"
            supplied = set(updated.at[key, "genes"].split(";")) if replacement else old
            retained = {mapped[gene] for gene in supplied if gene in mapped}
            masked = retained - anchor_genes
            records.append({"dataset": name, "family": row.family, "program": row.program,
                            "supplied_genes": len(old), "registry_control_genes": len(original_kept),
                            "registry_masked_genes": len(original_kept - anchor_genes),
                            "definition_source": "refit_S_controls" if replacement else "supplied",
                            "definition_genes": len(supplied), "n_eligible": len(retained), "n_masked": len(masked),
                            "eligible": len(retained) >= 4, "masked_eligible": len(masked) >= 4})
            if len(retained) >= 4:
                for gene in sorted(retained):
                    members.append((name, "family", row.family, row.program, gene, 1 / len(retained),
                                    gene in masked and len(masked) >= 4))
        for row in truth.itertuples():
            members.append((name, "anchor", "shared_manual_v2", row.program_id, row.stable_gene_id, row.weight, False))
    return pd.DataFrame(records), pd.DataFrame(members, columns=[
        "dataset", "role", "family", "program", "stable_gene_id", "weight", "masked_input"])
