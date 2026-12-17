"""Publication display order and labels for the frozen measured assays and hidden RNA groups."""

ASSAYS = {
    "original": ("Glycolysis + G1/S", "#0D6D5D"),
    "cell_cycle": ("E2F + G2/M", "#9C4742"),
    "bioenergetics": ("OXPHOS + fatty acids", "#507D38"),
    "growth": ("MYC + mTORC1", "#956824"),
    "proteostasis": ("Unfolded protein + secretion", "#35698E"),
    "redox_hypoxia": ("ROS + hypoxia", "#775689"),
    "inflammatory": ("IFNα + TNF/NF-κB", "#9B466F"),
}

GROUPS = {
    "Cell cycle and DNA repair": ("Cell cycle\n& repair", "Cell cycle and DNA repair", 7),
    "Respiration and mitochondria": ("Respiration", "Respiration and mitochondria", 5),
    "Metabolism": ("Metabolism", "Metabolism", 6),
    "RNA and translation": ("RNA &\ntranslation", "RNA and translation", 7),
    "Stress response": ("Stress", "Stress response", 3),
    "Degradation": ("Degradation", "Degradation", 2),
}

SCREENS = {"norman": ("Norman", "K562 activation", 104), "wessels": ("Wessels", "THP-1 knockdown", 136)}
