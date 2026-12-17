import pandas as pd


def family_counts(eligibility):
    """Count supplied, control-qualified and anchor-disjoint panels before viewing model errors."""
    required = ["dataset", "family", "program", "eligible", "masked_eligible", "n_eligible", "n_masked"]
    panels = eligibility[required]
    if (panels.duplicated(["dataset", "family", "program"]).any() or
            not panels.eligible.equals(panels.n_eligible.ge(4)) or
            not panels.masked_eligible.equals(panels.n_masked.ge(4))):
        raise ValueError("Eligibility rows must match the four-gene gate, including after masking.")
    rows = []
    for (dataset, family), block in panels.groupby(["dataset", "family"], sort=True):
        qualified = block.loc[block.eligible]
        rows.append(dict(dataset=dataset, family=family, panels_supplied=len(block),
                         panels_control_pass=len(qualified), control_pass_share=len(qualified)/len(block),
                         panels_after_anchor_mask=int(block.masked_eligible.sum()),
                         median_genes_qualified=qualified.n_eligible.median(),
                         median_genes_after_anchor_mask=qualified.n_masked.median()))
    return pd.DataFrame(rows)
