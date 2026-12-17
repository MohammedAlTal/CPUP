import numpy as np


def assay_block(common, measured, assay, input_side):
    """Give each endpoint six anchor-parent features and only the permitted central double measurements."""
    if assay == "none":
        return common
    column = {"original": 0, "cell_cycle": 1}[assay]
    central = measured[input_side, :, column, :]
    return np.concatenate((common, np.broadcast_to(central, (len(common), *central.shape))), axis=-1)
