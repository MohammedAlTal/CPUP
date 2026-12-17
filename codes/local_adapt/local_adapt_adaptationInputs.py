import numpy as np
import pandas as pd

from ..family_models.feature_block import feature_block
from ..screen_transfer_models.assay_block import assay_block
from ..screen_transfer_models.read_transfer_screen import read_transfer_screen
from ..screen_transfer_models.transfer_features import transfer_features
from .calibration_orders import calibration_orders
from .frozen_transfer import frozen_transfer
from .local_reference import local_reference


def adaptation_inputs(root, *, destinations=("wessels", "norman")):
    """Yield the fixed destination data, cell views, and matched training draws for each transferred assay."""
    register = root / "results/local_adaptation/sampling-orders.csv.gz"
    archived_orders = pd.read_csv(register) if register.is_file() else None
    if archived_orders is not None and set(archived_orders.destination) != {"norman", "wessels"}:
        raise ValueError("Expected the archived training orders for both screens.")
    sources = {"norman": "wessels", "wessels": "norman"}
    for destination in destinations:
        source = sources[destination]
        data = read_transfer_screen(root, destination, training=True)
        sampled = calibration_orders(destination, data["pair_ids"], data["folds"])
        if archived_orders is not None:
            original = archived_orders.loc[archived_orders.destination.eq(destination)].reset_index(drop=True)
            pd.testing.assert_frame_equal(original, sampled, check_exact=True)
            sampled = original
        # Only the full parent singles are inputs; the source ensemble has already been frozen.
        data.pop("half_single")
        own, common, measured, scale = transfer_features(data, data["scale"], data["assay_scale"])
        truth = data["outcome"][::-1] / scale
        addition = own[0, :, :, 0]
        for assay in ("original", "cell_cycle"):
            center = [assay_block(common, measured, assay, side)[0] for side in range(2)]
            x = np.stack([feature_block(own[0], extra) for extra in center])
            if x.shape != (*truth.shape, 11):
                raise ValueError("Expected 11 fixed features per program and cell view.")
            transfer = frozen_transfer(root, source, destination, data, scale, addition, assay)
            anchors = np.stack((transfer, np.broadcast_to(addition, truth.shape)), axis=-1)
            archived = local_reference(root, destination, assay, data, scale, truth)
            yield source, destination, assay, data, sampled, x, truth, anchors, archived
