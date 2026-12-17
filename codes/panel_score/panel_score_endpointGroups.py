import pandas as pd


def endpoint_groups():
    """Assign each frozen shared RNA program to one descriptive biological group."""
    groups = {
        "Cell cycle and DNA repair": ["g1s_replication", "mcm_prereplication_complex", "cellcycle_S", "cellcycle_G2M",
                                      "dna_replication_fork", "homologous_recombination_fanconi",
                                      "chromosome_condensation_cohesion", "kinetochore_spindle_checkpoint"],
        "Respiration and mitochondria": ["mitochondrial_biogenesis", "oxphos_complex_I", "oxphos_complex_III_IV_V",
                                        "oxphos_complex_V", "tca_cycle"],
        "Metabolism": ["glycolytic_enzymes", "pentose_phosphate_nadph", "serine_glycine_one_carbon",
                       "purine_synthesis", "pyrimidine_dntp_synthesis", "fatty_acid_lipogenesis_srebp1",
                       "cholesterol_biosynthesis_srebp2"],
        "RNA and translation": ["mitochondrial_ribosome", "cytosolic_ribosomal_proteins",
                                "translation_initiation_elongation", "aminoacyl_trna_synthetases",
                                "ribosome_biogenesis_nucleolar", "spliceosome_core", "general_transcription_machinery"],
        "Stress response": ["nrf2_antioxidant_targets", "atf4_integrated_stress", "unfolded_protein_response"],
        "Degradation": ["lysosome_vatpase_tfeb", "proteasome_core"],
    }
    return pd.DataFrame([(group, panel) for group, panels in groups.items() for panel in panels],
                        columns=["endpoint_group", "panel_id"]).set_index("panel_id", verify_integrity=True)
