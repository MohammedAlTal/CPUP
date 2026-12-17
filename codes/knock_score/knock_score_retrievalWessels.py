import hashlib
import json

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

from .cohort_audit_column import cohort_audit_column
from .response_half_mask import response_half_mask
from .wessels_single_cells import wessels_single_cells


def retrieval_wessels(root, output):
    """Extract a control-selected THP-1 endpoint and separate primary and corroborating measurements."""
    source = root / "data/h5ad/WesselsSatija2023.h5ad"
    freeze = root / "results/wessels_freeze"
    expected = json.loads((freeze / "manifest.json").read_text())["inputs"]
    with source.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != expected[str(source.relative_to(root))]:
            raise ValueError("Wessels count source changed.")
    pairs = pd.read_csv(freeze / "pairs.csv")
    names = pairs.target_a + "_" + pairs.target_b
    with h5py.File(source, "r") as f:
        _, assignments, support = wessels_single_cells(f, 4480)
        meta = pd.DataFrame({name:cohort_audit_column(f,"obs/"+field) for name,field in [
            ("lane","10X_lane"), ("array","CRISPRcas13_Array"), ("label","perturbation"),
            ("barcode","cell_barcode"), ("role","Guide.Class")]})
        symbols = pd.Index(cohort_audit_column(f,"var/gene_symbol")[:20631])
        x = f["X"]
        counts = csr_matrix((x["data"][:], x["indices"][:], x["indptr"][:]),shape=x.attrs["shape"])[:, :20631]
    meta.loc[assignments.source_row, "pool"] = assignments.pool.to_numpy()
    duplicate = pd.read_csv(root / "results/wessels_counts/duplicate-symbols.csv")
    eligible = ~symbols.isin(set(support.index) | {"DCAF1","VPRBP"} | set(duplicate.local_symbol))
    ref = meta.pool.eq("S").to_numpy()
    abundance = np.asarray(counts[ref].sum(axis=0)).ravel()
    columns = np.argsort(-abundance.astype(float),kind="stable")
    cols = columns[eligible[columns]][:1000]
    if len(set(symbols[cols])) != 1000 or abundance[cols].min() <= 0:
        raise ValueError("Invalid S-control gene selection.")
    total = np.asarray(counts.sum(axis=1)).ravel()
    values = np.log2(1 + counts[:,cols].toarray().astype(float)*1e4/total[:,None])
    controls = {p:values[meta.pool.eq(p)].mean(axis=0) for p in "SDT"}
    singles = meta.loc[meta.role.eq("Single") & meta.label.isin(support.index[support.used])].sort_values("barcode")
    blocks = singles.groupby(["label","lane"],sort=True).indices.values()
    first = response_half_mask(len(singles),blocks,4551)
    targets = support.index[support.used]
    halves = []
    for keep, pool in [(first,"S"),(~first,"T")]:
        selected = singles.loc[keep]
        halves.append(np.stack([values[selected.index[selected.label.eq(p)]].mean(axis=0) for p in targets])-controls[pool])
    arrays, pooled, sizes = [], [], []
    for label in names:
        subset = meta.loc[meta.label.eq(label) & meta.role.eq("Dual")]
        groups = [v.index for _,v in subset.groupby("array",sort=True)]
        pooled.append(values[subset.index].mean(axis=0)-controls["D"])
        sizes.append([len(x) for x in groups]+[0]*(2-len(groups)))
        arrays.append([values[idx].mean(axis=0)-controls[role] for role,idx in zip("DT",groups)]
                      + [np.full(1000,np.nan)]*(2-len(groups)))
    sizes = np.array(sizes)
    if (not np.array_equal(sizes.sum(1),pairs.n_cells) or (sizes.min(1)>=30).sum()!=86
            or not np.isfinite(halves).all()):
        raise ValueError("Unexpected orientation support or empty single half.")
    output.parent.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(output, genes=symbols[cols].to_numpy(dtype=str), controls=controls["S"],
                        singles=halves[0], corroboration_singles=halves[1], doubles=pooled,
                        orientation_1=np.array(arrays)[:,0], orientation_2=np.array(arrays)[:,1],
                        support=sizes, parents=np.column_stack([targets.get_indexer(pairs[k]) for k in ["target_a","target_b"]]),
                        targets=targets.to_numpy(dtype=str), folds=pairs.development_fold.to_numpy(),
                        pairs=names.to_numpy(dtype=str))
    return output
