import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

from .cohort_audit_column import cohort_audit_column
from .departure_programs import PROGRAMS
from .error_wessels_views import error_wessels_views


def error_wessels(root: Path):
    """Build matched THP-1 splits and retain the original full-view reference and lane-deletion control."""
    source = root/"data/h5ad/WesselsSatija2023.h5ad"
    digest = json.loads((root/"results/wessels_freeze/manifest.json").read_text())["inputs"][str(source.relative_to(root))]
    with source.open("rb") as f:
        if hashlib.file_digest(f,"sha256").hexdigest()!=digest:
            raise ValueError("Unexpected source counts.")
    directory = root/"results/residual_networks"
    markers = pd.read_csv(directory/"markers.csv").dropna(subset=["program"])
    programs = list(PROGRAMS.values())
    with np.load(root/"data/program-panels/thp1-review-v1/retrieval.npz",allow_pickle=False) as z:
        valid = z["support"].min(1)>=30
        pairs = z["pairs"][valid]
        parents = z["targets"][z["parents"][valid]]
        expected = z["support"][valid]
        inputs = pd.Index(z["genes"]).get_indexer(markers.symbol)
        original = [z["orientation_"+str(i)][valid][:,inputs]-
                    z[k][z["parents"][valid]].sum(1)[:,inputs]
                    for i,k in enumerate(("singles","corroboration_singles"),1)]
    with h5py.File(source,"r") as f:
        meta = pd.DataFrame({name:cohort_audit_column(f,"obs/"+field) for name,field in [
              ("barcode","cell_barcode"), ("role","Guide.Class"), ("label","perturbation"),
              ("lane","10X_lane"), ("construct","CRISPRcas13_Array")]})
        genes = pd.Index(cohort_audit_column(f,"var/gene_symbol")[:20631])
        x = f["X"]
        counts = csr_matrix((x["data"][:],x["indices"][:],x["indptr"][:]),shape=x.attrs["shape"])[:,:20631]
    lookup = pd.Series(np.arange(len(genes)),index=genes).loc[markers.symbol]
    if len(lookup)!=177 or inputs.min()<0 or len(pairs)!=86 or not meta.barcode.is_unique:
        raise ValueError("Unexpected THP-1 marker or pair coverage.")
    x = np.log2(1+counts[:,lookup.values].toarray().astype(float)*1e4/np.asarray(counts.sum(1)))
    weights = pd.get_dummies(markers.program,dtype=float)[programs].to_numpy()
    weights /= weights.sum(0)
    values = x @ weights
    old = pd.read_csv(directory/"profiles.csv").query("screen=='Wessels'")
    full = np.stack([v @ weights for v in original])
    for h,name in enumerate(("shared","measured")):
        np.testing.assert_allclose(full[h],old.loc[old["view"].eq(name)].set_index("pair").loc[pairs,programs],atol=1e-10,rtol=0)
    views,support,conditions = error_wessels_views(meta,values,pairs,parents)
    omitted,support_alt,_ = error_wessels_views(meta.loc[meta.lane.ne("L1")],values,pairs,parents)
    for i in range(2):
        np.testing.assert_array_equal(support[:,i::2,-86:].sum(1),np.tile(expected[:,i],(len(views),1)))
    if not np.all(support.sum((1,2))==22966) or support.min()<7 or support_alt.min()<6:
        raise ValueError("Unexpected support across the disjoint partitions.")
    return dict(views=views, without_L1=omitted, parents=parents, programs=np.array(programs), full=full,
                conditions=conditions,support=support,support_without_L1=support_alt,source_hash=np.array(digest))
