"""Use shared label positions for the eight displayed Norman network views."""

import numpy as np
import pandas as pd

from .program_labels import PROGRAM_LABELS


def network_program_positions(endpoints: pd.DataFrame) -> pd.DataFrame:
    """Arrange the 16 displayed programs around a convex boundary with labels outside the edges."""
    # The cyclic order was chosen to reduce interleaved edge endpoints across the eight fixed views.
    banks = [
        ["oxphos_complex_I", "mitochondrial_ribosome", "spliceosome_core", "lysosome_vatpase_tfeb",
         "serine_glycine_one_carbon", "aminoacyl_trna_synthetases", "ribosome_biogenesis_nucleolar",
         "translation_initiation_elongation"],
        ["oxphos_complex_III_IV_V", "oxphos_complex_V", "proteasome_core", "glycolytic_enzymes",
         "purine_synthesis", "cellcycle_G2M", "chromosome_condensation_cohesion", "pyrimidine_dntp_synthesis"],
    ]
    colors = {
        "RNA and translation": ("#B39BCC", ["mitochondrial_ribosome", "spliceosome_core", "aminoacyl_trna_synthetases",
                                           "ribosome_biogenesis_nucleolar", "translation_initiation_elongation"]),
        "Degradation": ("#DE987E", ["lysosome_vatpase_tfeb", "proteasome_core"]),
        "Respiration": ("#65A8B8", ["oxphos_complex_I", "oxphos_complex_III_IV_V", "oxphos_complex_V"]),
        "Metabolism": ("#D7A14E", ["glycolytic_enzymes", "purine_synthesis", "pyrimidine_dntp_synthesis",
                                  "serine_glycine_one_carbon"]),
        "Cell cycle": ("#7BA380", ["cellcycle_G2M", "chromosome_condensation_cohesion"]),
    }
    primary = endpoints.loc[endpoints.role.eq("primary")].set_index("program_id", verify_integrity=True)
    if set(primary.index) != set(PROGRAM_LABELS):
        raise ValueError("Expected the frozen 32-program register.")
    nodes = primary[["endpoint_label"]].copy()
    nodes["short_label"] = nodes.index.map(PROGRAM_LABELS)
    nodes[["x", "y"]] = np.nan
    for sign, members in zip([-1, 1], banks):
        y = np.linspace(.91, -.91, len(members))
        nodes.loc[members, "y"] = y
        nodes.loc[members, "x"] = sign * (1-y*y)**.5
    for name, (color, members) in colors.items():
        nodes.loc[members, "function"] = name
        nodes.loc[members, "color"] = color
    return nodes.reset_index()
