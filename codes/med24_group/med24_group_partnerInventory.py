import pandas as pd

from ..mediator_pairs.guide_inventory import SUBUNITS
from ..mediator_pairs.resolve_pair_support import resolve_pair_support


def partner_inventory(root):
    """Match every outside partner of MED24 in the cell inventory to the frozen Wessels counts."""
    guides = pd.read_csv(root / "results/med24_partners/source/guide-order-support.csv")
    audit = pd.read_csv(root / "results/cohort_audit/external-pair-support.csv").query("dataset == 'wessels'")
    outside = ((audit.target_a.eq("MED24") & ~audit.target_b.isin(SUBUNITS)) |
               (audit.target_b.eq("MED24") & ~audit.target_a.isin(SUBUNITS)))
    expected = set(audit.loc[outside, "target_a"] + "+" + audit.loc[outside, "target_b"])
    pairs = resolve_pair_support(root, guides, expected, audit)
    partner = pairs.target_a.where(pairs.target_b.eq("MED24"), pairs.target_b)
    if not partner.equals(pairs.partner) or pairs.partner.duplicated().any():
        raise ValueError("MED24 partner identity or coverage differs from source counts.")
    return pairs.sort_values("partner").reset_index(drop=True)
