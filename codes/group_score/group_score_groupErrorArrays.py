from ..rotation_visuals.panel_labels import GROUPS
from .paired_error_arrays import MODELS, N_DRAWS, paired_error_arrays


def group_error_arrays(rows):
    """Validate the frozen group sizes and align their errors by pair and training draw."""
    sizes = rows[["endpoint_group", "n_programs"]].drop_duplicates().set_index("endpoint_group", verify_integrity=True)
    if sizes.n_programs.to_dict() != {group: details[2] for group, details in GROUPS.items()}:
        raise ValueError("Unexpected number of hidden programs in a biological group.")
    return paired_error_arrays(rows, "endpoint_group", GROUPS)
