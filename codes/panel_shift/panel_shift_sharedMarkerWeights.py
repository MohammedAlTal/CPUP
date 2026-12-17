import pandas as pd


def shared_marker_weights(definitions, review):
    """Encode each reviewed program as equal retained-marker weights over the shared candidate symbols."""
    symbols = sorted(set(definitions.shared_markers.str.split("|", regex=False).explode()))
    weights = pd.DataFrame(index=pd.Index(symbols, name="gene"), columns=review.program_id, dtype=float)
    for program in review.loc[review.eligible_for_scoring].itertuples():
        markers = program.eligible_markers.split("|")
        weights[program.program_id] = 0.0
        weights.loc[markers, program.program_id] = 1.0 / len(markers)
    return weights
