"""Manually routed positions for the published, fixed training-edge display."""

COLORS = {
    "Cell cycle and DNA repair": "#A74A3B",
    "Respiration and mitochondria": "#657F33",
    "Metabolism": "#A76A19",
    "RNA and translation": "#35778B",
    "Stress response": "#AB5182",
    "Degradation": "#625787",
}

# Each connected component occupies its own row or block. Node labels sit below
# the horizontal paths, apart from the small number of vertical links.
POSITIONS = {
    "norman": {
        "oxphos_complex_I": (.58, 2.49),
        "oxphos_complex_III_IV_V": (2.13, 2.49),
        "oxphos_complex_V": (3.73, 2.49),
        "mitochondrial_ribosome": (5.5, 2.49),
        "proteasome_core": (4.62, 3.55),
        "ribosome_biogenesis_nucleolar": (7.5, 2.49),
        "purine_synthesis": (6.84, 3.55),
        "translation_initiation_elongation": (8.18, 3.55),
        "pyrimidine_dntp_synthesis": (9.45, 2.49),
        "chromosome_condensation_cohesion": (11.29, 3.34),
        "kinetochore_spindle_checkpoint": (11.29, 1.96),
        "spliceosome_core": (1.15, .7),
        "lysosome_vatpase_tfeb": (2.95, .7),
        "unfolded_protein_response": (4.95, .7),
        "aminoacyl_trna_synthetases": (8.13, .7),
        "atf4_integrated_stress": (10.4, .7),
    },
    "wessels": {
        "homologous_recombination_fanconi": (.85, 3.32),
        "chromosome_condensation_cohesion": (2.36, 3.32),
        "cellcycle_S": (3.94, 3.32),
        "oxphos_complex_I": (6.06, 3.32),
        "dna_replication_fork": (7.88, 3.32),
        "mitochondrial_ribosome": (9.77, 3.56),
        "oxphos_complex_III_IV_V": (9.77, 2.75),
        "nrf2_antioxidant_targets": (.85, 1.99),
        "pyrimidine_dntp_synthesis": (2.55, 1.99),
        "purine_synthesis": (4.28, 1.99),
        "cholesterol_biosynthesis_srebp2": (6.05, 1.99),
        "serine_glycine_one_carbon": (8.75, 1.62),
        "cellcycle_G2M": (10.65, 1.62),
        "lysosome_vatpase_tfeb": (.77, .68),
        "aminoacyl_trna_synthetases": (2.29, .68),
        "translation_initiation_elongation": (3.87, .68),
        "fatty_acid_lipogenesis_srebp1": (5.51, .68),
        "unfolded_protein_response": (7.30, .68),
        "mitochondrial_biogenesis": (9.30, .40),
        "ribosome_biogenesis_nucleolar": (11.0, .40),
    },
}


def panel_positions(dataset, graph):
    """Ensure every displayed, connected endpoint has exactly one assigned position."""
    pos = POSITIONS[dataset]
    if set(graph.nodes) != set(pos):
        raise ValueError(f"The {dataset} component layout no longer matches the displayed training links.")
    return pos
