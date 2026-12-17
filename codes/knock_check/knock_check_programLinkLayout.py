"""Manuscript coordinates in typographic points, with a separate corridor for each row label."""

HUB_POSITIONS = {"glycolytic_enzymes": (118, 318), "mitochondrial_ribosome": (542, 318)}

# Both hubs connect to these row nodes at the sides of a shared program label.
# The middle gap carries the direct link between the two hubs.
PARTNER_ROWS = {
    "oxphos_complex_I": 400, "oxphos_complex_III_IV_V": 379,
    "oxphos_complex_V": 358, "proteasome_core": 337,
    "ribosome_biogenesis_nucleolar": 299, "spliceosome_core": 278,
    "purine_synthesis": 257, "pyrimidine_dntp_synthesis": 236,
}

# x, y and vertical label offset. The two diagonals of the middle square meet at their midpoints.
NEIGHBORHOOD_POSITIONS = {
    "oxphos_complex_I": (52, 156, 16), "oxphos_complex_III_IV_V": (144, 156, 16),
    "proteasome_core": (52, 93, -15), "oxphos_complex_V": (144, 93, -15),
    "ribosome_biogenesis_nucleolar": (243, 156, 16), "purine_synthesis": (337, 156, 16),
    "pyrimidine_dntp_synthesis": (243, 93, -21), "spliceosome_core": (337, 93, -15),
    "lysosome_vatpase_tfeb": (415, 93, -15),
    "serine_glycine_one_carbon": (497, 128, 17), "aminoacyl_trna_synthetases": (611, 128, -17),
}
