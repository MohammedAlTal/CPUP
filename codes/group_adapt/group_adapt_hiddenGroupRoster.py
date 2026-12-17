import pandas as pd

from ..cross_panel_review.endpoint_groups import endpoint_groups
from ..rotation_visuals.panel_labels import GROUPS


def hidden_group_roster(hidden_programs):
    """Verify exactly one of the six frozen group assignments for each hidden program."""
    programs = pd.Index(hidden_programs, name="panel_id")
    if not programs.is_unique:
        raise ValueError("Hidden program IDs must be unique.")
    assignments = endpoint_groups().drop(["g1s_replication", "glycolytic_enzymes"])
    if set(programs) != set(assignments.index):
        raise ValueError("The frozen set of hidden program IDs has changed.")
    roster = assignments.reindex(programs)
    sizes = roster.endpoint_group.value_counts().to_dict()
    if roster.isna().any().any() or sizes != {group: values[2] for group, values in GROUPS.items()}:
        raise ValueError("The hidden group assignment or the number of programs has changed.")
    return roster
