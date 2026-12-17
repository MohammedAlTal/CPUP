import pandas as pd


def check_replay_tables(actual, archive, names):
    """Check every field and row in each regenerated table at the archived export precision."""
    for name in names:
        pd.testing.assert_frame_equal(pd.read_csv(actual / name), pd.read_csv(archive / name),
                                      rtol=1e-8, atol=1e-10, obj=str(name))
