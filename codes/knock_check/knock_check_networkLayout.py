import pandas as pd


def network_layout():
    """Return matched coordinates, direct labels and biological groups for the two screen networks."""
    rows = [
        (2.50, [
            ('proteasome_core', 'Proteasome', -3.30, 'Degradation', 0.000, 0.290),
        ]),
        (1.80, [
            ('oxphos_complex_V', 'ATP synthase', -0.35, 'Respiration', 0.478, 0.478),
        ]),
        (1.60, [
            ('glycolytic_enzymes', 'Glycolysis', 2.92, 'Metabolism', 0.000, 0.290),
        ]),
        (1.30, [
            ('oxphos_complex_I', 'Complex I', -1.50, 'Respiration', -0.480, -0.277),
        ]),
        (0.90, [
            ('oxphos_complex_III_IV_V', 'Complexes III/IV', -0.22, 'Respiration', 0.496, -0.381),
        ]),
        (-0.50, [
            ('ribosome_biogenesis_nucleolar', 'Ribosome\nbiogenesis', 1.16, 'RNA and translation', -0.713, 0.411),
            ('pyrimidine_dntp_synthesis', 'Pyrimidine /\ndNTP synthesis', 3.65, 'Metabolism', 0.496, -0.381),
        ]),
        (-1.90, [
            ('purine_synthesis', 'Purine\nsynthesis', 1.10, 'Metabolism', -0.496, 0.381),
        ]),
        (-2.25, [
            ('mitochondrial_ribosome', 'Mitochondrial\nribosome', -1.03, 'RNA and translation', -0.000, -0.379),
            ('spliceosome_core', 'Spliceosome', 2.82, 'RNA and translation', -0.000, -0.290),
            ('lysosome_vatpase_tfeb', 'Lysosome', 3.70, 'Degradation', 0.000, 0.290),
        ]),
        (-3.49, [
            ('serine_glycine_one_carbon', 'Serine / glycine /\none-carbon', -0.94, 'Metabolism', -0.000, -0.379),
            ('aminoacyl_trna_synthetases', 'tRNA charging', 1.15, 'RNA and translation', -0.000, -0.290),
        ]),
    ]
    entries = [(program, label, tier, x, y, family, dx, dy) for tier, (y, row) in enumerate(rows, 1)
               for program, label, x, family, dx, dy in row]
    return pd.DataFrame(entries, columns=["program_id", "label", "tier", "x", "y", "family", "label_dx", "label_dy"])
