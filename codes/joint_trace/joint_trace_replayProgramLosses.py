"""Reproduce endpoint-level ridge losses using the registered Norman pairs and matched gene draws."""
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from ..family_models.forecast_group import forecast_group
from ..random_family_features.iter_random_families import iter_random_families
from ..random_family_models.development_inputs import development_inputs


def replay_program_losses(root, scratch):
    """Replay all 500 co-response designs and reconcile endpoint, pair, draw and gene-map identities."""
    root, scratch = Path(root), Path(scratch)
    scratch.mkdir(parents=True, exist_ok=True)
    screen, family = "norman", "E_coresponse"
    data, pair_targets, parents = development_inputs(root, screen)
    programs = data["anchor_ids"].tolist()
    pairs = pd.DataFrame({"target_a": pair_targets[0], "target_b": pair_targets[1],
                          "development_fold": data["folds"]})
    keys = list(pairs.columns)
    endpoint_index = pd.MultiIndex.from_frame(pairs.merge(pd.DataFrame({"panel_id": programs}), how="cross"))
    loss_shape = (len(pairs), len(programs))
    archive = root / "results/random_family_models"
    biological = pd.read_csv(root / "results/family_models/norman-development-common.csv.gz",
                             usecols=[*keys, "panel_id", "family", "ridge", "scale", "observed"])
    values = ["ridge", "observed", "scale"]
    biological = biological.loc[biological.family.eq(family)].set_index([*keys, "panel_id"], verify_integrity=True)
    biological = biological.loc[endpoint_index, values]
    losses = np.full((500, *loss_shape), np.nan)
    with TemporaryDirectory(dir=scratch) as stage, threadpool_limits(limits=1):
        for draw, label, full, halves in iter_random_families(root, screen, 499, Path(stage)):
            if label != family:
                continue
            frames, _, _ = forecast_group(screen, "common", family, data["anchor_ids"], data["full_anchor"],
                                          data["half_anchor"], data["dev_anchor"], pair_targets, parents,
                                          data["folds"], (full, halves))
            scores = pd.concat(frames, ignore_index=True).set_index([*keys, "panel_id"], verify_integrity=True)
            scores = scores.loc[endpoint_index, values]
            if draw == 0:
                np.testing.assert_allclose(scores, biological, rtol=1e-10, atol=1e-10)
            losses[draw] = ((scores.ridge - scores.observed).abs() / scores.scale).to_numpy().reshape(loss_shape)

        hashes = pd.read_csv(archive / "norman-matching.csv.gz", usecols=["draw", "family", "donor_hash"])
        replay = pd.read_csv(Path(stage) / "norman-matching.csv.gz", usecols=["draw", "family", "donor_hash"])
        archive_maps = hashes.loc[hashes.family.eq(family)].set_index("draw", verify_integrity=True).sort_index()
        replay_maps = replay.loc[replay.family.eq(family)].set_index("draw", verify_integrity=True).sort_index()
        pd.testing.assert_frame_equal(replay_maps, archive_maps)
        np.testing.assert_array_equal(replay_maps.index, np.arange(len(losses)))
        if replay_maps.donor_hash.nunique() != len(losses):
            raise ValueError("Expected one unique gene assignment per registered draw.")

    registered = pd.read_csv(archive / "pair-errors.csv.gz",
                             usecols=["dataset", "family", "draw", *keys, "ridge_mae"])
    rows = registered.loc[registered.dataset.eq(screen) & registered.family.eq(family)]
    pair_errors = rows.pivot(index="draw", columns=keys, values="ridge_mae").sort_index()
    np.testing.assert_array_equal(pair_errors.index, np.arange(len(losses)))
    pair_errors = pair_errors.loc[:, pd.MultiIndex.from_frame(pairs)]
    np.testing.assert_allclose(losses.mean(axis=2), pair_errors.to_numpy(), rtol=1e-10, atol=1e-10)
    registered = pd.read_csv(archive / "draw-errors.csv")
    draw_errors = registered.loc[registered.dataset.eq(screen) & registered.family.eq(family)].sort_values("draw")
    np.testing.assert_array_equal(draw_errors.draw, np.arange(len(losses)))
    np.testing.assert_allclose(losses.mean(axis=(1, 2)), draw_errors.ridge_mae, rtol=1e-10, atol=1e-10)
    if not np.isfinite(losses).all():
        raise ValueError("Every matched draw must score all 32 programs on the same 104 pairs.")
    return losses, pairs, programs
