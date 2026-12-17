"""Freeze unscored opposite-screen forecasts from a source-only measured-panel fit."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from .assay_block import assay_block
from .frozen_forecasts import frozen_forecasts
from .read_transfer_screen import read_transfer_screen
from .source_parameters import source_parameters
from .transfer_features import transfer_features


def fit_transfer(root, source, destination, output):
    """Fit source-only models and save blinded destination predictions, source parameters and OOF checks."""
    if {source, destination} != {"norman", "wessels"}:
        raise ValueError("Specify Norman and Wessels in one direction.")
    train = read_transfer_screen(root, source, training=True)
    test = read_transfer_screen(root, destination)
    for key in ["programs", "centers", "hidden", "assay_ids", "score_names"]:
        np.testing.assert_array_equal(train[key], test[key])
    markers = pd.read_csv(root/"results/rotation_inputs/assay-markers.csv")
    roster = pd.read_csv(root/"results/cross_panel_inputs/marker-design.csv")
    used = markers.loc[markers.panel.isin(train["assay_ids"])]
    hidden_genes = roster.loc[roster.panel_role.eq("hidden") & roster.retained]
    if (used.stable_gene_id.nunique() != 26 or set(hidden_genes.program_id) != set(train["hidden"])
            or set(used.stable_gene_id) & set(hidden_genes.stable_gene_id)):
        raise ValueError("The gene-level marker budget or hidden program identities changed.")
    for i, assay in enumerate(train["assay_ids"]):
        for j, program in enumerate(train["score_names"][i]):
            selected = used.loc[used.panel.eq(assay) & used.score_index.eq(j)]
            if list(selected.program.unique()) != [program] or len(selected) != (9,4)[j]:
                raise ValueError("Unexpected measured score markers.")
    sbase, scommon, smeasured, sscale = transfer_features(train, train["scale"], train["assay_scale"])
    dscales = {"screen_singles":(test["scale"],test["assay_scale"]),
               "source_singles":(train["scale"],train["assay_scale"])}
    designs = {name:transfer_features(test,*scales) for name,scales in dscales.items()}
    dest_scale = designs["screen_singles"][3]
    records, coefficients, source_oof = [], [], []
    feature_names = ["sum","absolute_difference","product"]
    names = [*feature_names, *(f"{p}_{term}" for p in train["centers"] for term in feature_names)]
    n_test, n_train, n_hidden = len(test["pair_ids"]), len(train["pair_ids"]), len(train["hidden"])
    with threadpool_limits(limits=1):
        for assay in ["none", "original", "cell_cycle"]:
            columns = list(names)
            if assay != "none":
                measure = train["score_names"][list(train["assay_ids"]).index(assay)]
                columns.extend("measured_"+p for p in measure)
            for side in [0,1]:
                extra = assay_block(scommon, smeasured, assay, side)
                target = train["outcome"][1-side] / sscale
                params, calibrated, weights, oof = source_parameters(sbase, extra, target, train["folds"])
                shared = dict(source=source, destination=destination, input_half="AB"[side], truth_half="BA"[side], assay=assay)
                mean, divisor, intercept, slopes = params
                cmean, cdiv, cint, cbeta = calibrated
                table = weights.assign(**shared, panel_id=train["hidden"], intercept=intercept,
                                       sum_intercept=cint, sum_center=cmean[:,0], sum_divisor=cdiv[:,0],
                                       sum_slope=cbeta[:,0], source_scale=sscale)
                for j, col in enumerate(columns):
                    table["mean_"+col], table["divisor_"+col], table["slope_"+col] = mean[:,j], divisor[:,j], slopes[:,j]
                coefficients.append(table)
                source_oof.append(pd.DataFrame(dict(**shared, pair_id=np.repeat(train["pair_ids"],n_hidden),
                       development_fold=np.repeat(train["folds"],n_hidden), panel_id=np.tile(train["hidden"],n_train),
                       ridge=(oof*sscale).ravel())))
                for scaling, (base, common, measured, backscale) in designs.items():
                    x = assay_block(common, measured, assay, side)
                    pred = frozen_forecasts(base, x, backscale, params, calibrated, weights.repeatability_weight.to_numpy())
                    frame = pd.DataFrame(dict(**shared, scaling=scaling, pair_id=np.repeat(test["pair_ids"],n_hidden),
                            development_fold=np.repeat(test["folds"],n_hidden), panel_id=np.tile(test["hidden"],n_test),
                            scale=np.tile(dest_scale,n_test)))
                    for key, array in pred.items():
                        if not np.isfinite(array).all():
                            raise ValueError(f"Nonfinite {key} forecast.")
                        frame[key] = array.ravel()
                    records.append(frame)
    prefix = f"{source}-to-{destination}-"
    pair_overlap = set(map(frozenset, zip(train["target_a"], train["target_b"]))) & set(map(frozenset, zip(test["target_a"],test["target_b"])))
    meta = dict(source=source, destination=destination, training_pairs=n_train, forecast_pairs=n_test,
                source_single_targets=len(train["targets"]), destination_single_targets=len(test["targets"]),
                shared_single_symbols=sorted(set(train["targets"]) & set(test["targets"])),
                shared_pair_parent_symbols=sorted((set(train["target_a"])|set(train["target_b"])) &
                                                   (set(test["target_a"])|set(test["target_b"]))),
                shared_unordered_pairs=[sorted(p) for p in sorted(pair_overlap, key=sorted)],
                destination_hidden_outcomes_read=False, coefficients_fitted_once_per_source_orientation=True,
                rms_floor=.05, ridge_penalty=.1, repeatability_penalty=.25, sha256={})
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as tmp:
        stage = Path(tmp)
        for label, blocks in [("predictions",records), ("source-parameters",coefficients), ("source-oof",source_oof)]:
            path = stage/(prefix+label+".csv.gz")
            pd.concat(blocks,ignore_index=True).to_csv(path,index=False,float_format="%.12g",compression={"method":"gzip","mtime":0})
            meta["sha256"][path.name] = sha256(path.read_bytes()).hexdigest()
        manifest = prefix+"receipt.json"
        (stage/manifest).write_text(json.dumps(meta,indent=2)+"\n")
        for name in [*meta["sha256"], manifest]:
            (stage/name).replace(output/name)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--source", required=True, choices=["norman","wessels"])
    cli.add_argument("--destination", required=True, choices=["norman","wessels"])
    cli.add_argument("--root", type=Path, default=Path.cwd())
    cli.add_argument("--output-dir",type=Path)
    args = cli.parse_args()
    fit_transfer(args.root,args.source,args.destination,args.output_dir or args.root/"results/screen_transfer_models")
