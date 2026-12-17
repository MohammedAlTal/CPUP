import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from .departure_rho import departure_rho
from .error_estimates import error_estimates
from .error_evaluate import error_evaluate
from .error_simulation import error_simulation
from .error_subtraction import error_subtraction
from .v1_release_files import v1_release_files


INPUTS = ["data/program-panels/measurement-error/wessels.npz","data/program-panels/measurement-error/norman.npz",
          "data/program-panels/thp1-review-v1/retrieval.npz","results/residual_networks/markers.csv",
          "results/residual_networks/original-programs.csv","results/residual_networks/edges.csv",
          "mkd/ensemble/measurement-error.md"]


def error_cli():
    """Estimate repeatable networks and score them on disjoint measurement blocks in both screens."""
    arg = argparse.ArgumentParser(description="Test measurement-error-aware residual networks.")
    arg.add_argument("--root",type=Path,default=Path.cwd())
    arg.add_argument("--refresh",action="store_true",help="Regenerate the aggregate inputs from the local source files.")
    args = arg.parse_args()
    root = args.root.resolve()
    if args.refresh:
        from .error_norman import error_norman
        from .error_wessels import error_wessels
        (root/INPUTS[0]).parent.mkdir(parents=True,exist_ok=True)
        for f,extract in zip(INPUTS[:2],(error_wessels,error_norman),strict=True):
            np.savez_compressed(root/f,**extract(root))
    with np.load(root/INPUTS[0],allow_pickle=False) as arr:
        w = dict(arr)
    with np.load(root/INPUTS[1],allow_pickle=False) as arr:
        n = dict(arr)
    if w["views"].shape!=(50,4,86,8) or n["views"].shape!=(50,4,104,4):
        raise ValueError("Unexpected technical partition shapes.")
    base = root/"results/residual_networks"
    w_ref = pd.read_csv(base/"edges.csv")
    n_ref = pd.read_csv(base/"original-programs.csv")
    ii = np.triu_indices(8,1)
    for x,ref in zip(w["full"],[w_ref.W_shared,w_ref.W_measured],strict=True):
        np.testing.assert_allclose(departure_rho(x)[ii],ref,atol=1e-10,rtol=0)
    np.testing.assert_allclose(departure_rho(n["full"])[np.triu_indices(4,1)],n_ref.rho,atol=1e-10,rtol=0)
    out = root/"results/measurement_error"
    out.mkdir(exist_ok=True,parents=True)
    with threadpool_limits(limits=1), TemporaryDirectory(dir=out) as tmp:
        parts = []
        for setting,source in [("primary",w),("orientation",w),("without_L1",w),("norman",n)]:
            parts.append(error_evaluate(source,setting))
            print("Scored",setting,flush=True)
        tables = {k:pd.concat([b[k] for b in parts],ignore_index=True) for k in parts[0]}
        tables["subtraction"] = error_subtraction(root)
        fitted,_,_ = error_estimates(w["full"],w["parents"])
        np.testing.assert_allclose(fitted["cross"][ii],w_ref.crossed_mean,atol=1e-10,rtol=0)
        tables["full-wessels"] = pd.DataFrame(dict(program_a=w_ref.program_a,program_b=w_ref.program_b,
                                             **{k:v[ii] for k,v in fitted.items()}))
        tables["full-norman"] = n_ref[["panel_a","panel_b","rho"]].copy()
        tables["full-norman"]["mean_split_estimate"] = tables["edges"].query("setting=='norman'").adaptive.to_numpy()
        tables["simulation"] = error_simulation(w["parents"])
        stage = Path(tmp)
        for name,table in tables.items():
            table.to_csv(stage/(name+".csv"),index=False,float_format="%.12g")
        receipt = dict(inputs={f:hashlib.sha256((root/f).read_bytes()).hexdigest() for f in INPUTS},
                       outputs=v1_release_files(stage),seeds=[44810,44859],simulation_seed=44861,
                       primary="Mean squared error of 28 edges against held-out crossed rank covariance, two directions.",
                       scope="Repeated allocations of the same cells and pairs. No latent correlation or causal identification.")
        (stage/"manifest.json").write_text(json.dumps(receipt,indent=2)+"\n")
        for f in stage.iterdir():
            f.replace(out/f.name)
    print(out)


if __name__=="__main__":
    error_cli()
