import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .assign_arms import ARMS, TREATMENTS
from .primary_markers import primary_markers


def third_order(register, archive, output):
    """Calculate the eight-arm log-RNA contrast and masked-marker sensitivity within each treatment."""
    members = primary_markers(register)
    with np.load(archive, allow_pickle=False) as data:
        counts, library = data["counts"], data["library"]
        ids = pd.Index(data["gene_ids"])
        np.testing.assert_array_equal(data["arms"], ARMS)
        np.testing.assert_array_equal(data["treatments"], TREATMENTS)
    if counts.shape != (3,8,2,len(ids)) or library.shape != (3,8,2) or not ids.is_unique:
        raise ValueError("Unexpected treatment, factorial, half or marker axis.")
    members["matched_stable_id"] = members.stable_gene_id.isin(ids)
    members["direct_target"] = members.norman_symbol.isin(["ATF6", "ERN1", "EIF2AK3"])
    expr = np.concatenate([counts.sum(axis=2, keepdims=True),counts], axis=2)
    totals = np.concatenate([library.sum(axis=2, keepdims=True),library], axis=2)
    log_rna = np.log2(1e6 * expr / totals[...,None] + .05)
    scores, contrasts = [], []
    for name, group in members.groupby("program_id", sort=True):
        keep = group.loc[group.matched_stable_id]
        masked = keep.loc[~keep.direct_target]
        if len(masked) < 4:
            raise ValueError(f"Fewer than four matched genes: {name}.")
        for label, panel in [("primary",keep), ("remove_direct_targets",masked)]:
            view = log_rna[..., ids.get_indexer(panel.stable_gene_id)].mean(axis=-1)
            delta = np.einsum("tah,a->th", view, [-1,1,1,1,-1,-1,-1,1])
            # Independent algebra: difference of the two two-factor contrasts across the third arm.
            alternative = (view[:,7]-view[:,6]-view[:,5]+view[:,3]) - (view[:,4]-view[:,2]-view[:,1]+view[:,0])
            np.testing.assert_allclose(delta, alternative, atol=1e-12)
            for t,treatment in enumerate(TREATMENTS):
                contrasts.append((name,treatment,label,len(group),len(panel),len(keep.loc[keep.direct_target]),*delta[t],
                                  np.sign(delta[t,1]) == np.sign(delta[t,2]) == np.sign(delta[t,0])))
                if label == "primary":
                    for a,arm in enumerate(ARMS):
                        scores.append((name,treatment,arm,len(panel),*view[t,a]))
    output.mkdir(exist_ok=True, parents=True)
    fields = ["program","treatment","markers","n_registered","n_used","n_matched_direct","third_order_log2",
              "half_a_log2","half_b_log2","both_halves_same_sign_as_full"]
    pd.DataFrame(contrasts, columns=fields).to_csv(output/"third-order.csv", index=False, float_format="%.12g")
    pd.DataFrame(scores, columns=["program","treatment","arm","n_markers","mean_log2_cpm","half_a","half_b"]).to_csv(
        output/"arm-scores.csv", index=False, float_format="%.12g")
    members.to_csv(output/"marker-coverage.csv", index=False)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=third_order.__doc__)
    p.add_argument("--register",type=Path,default=Path("results/shared_panel_freeze/markers.csv"))
    p.add_argument("--counts",type=Path,default=Path("results/adamson_triple/arm-counts.npz"))
    p.add_argument("--output",type=Path,default=Path("results/adamson_triple"))
    args=p.parse_args()
    third_order(args.register,args.counts,args.output)
