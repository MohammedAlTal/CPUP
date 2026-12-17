"""Model and program labels used in the Norman ensemble comparisons."""

MODEL_LABELS = {
    "zero": "Zero shift",
    "addition": "Addition",
    "calibrated_addition": "Calibrated addition",
    "ridge": "Ridge",
    "equal_blend": "Equal blend",
    "shared_blend": "Shared weight",
    "program_blend": "Program weights",
    "repeatability_blend": "Repeatability penalty",
}

PRIMARY_PROGRAMS = ("g1s_replication", "mhci_loading", "glycolytic_enzymes", "erythroid_output")
RELATIONSHIP_SOURCES = {
    "observed_shift": "Measured RNA", "addition": "Addition", "ridge": "Ridge",
    "program_blend": "Program weights", "repeatability_blend": "Repeatability\npenalty",
}
