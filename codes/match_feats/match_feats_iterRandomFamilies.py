import hashlib

import numpy as np
import pandas as pd
from scipy import sparse

from .eligible_genes import eligible_genes
from .marker_permutation import marker_permutation
from .matching_strata import matching_strata
from .parent_shifts import parent_shifts


def iter_random_families(root, screen, n_draws, audit_dir):
    """Yield measured biological and randomized single inputs; write replay hashes and match diagnostics."""
    if n_draws < 0:
        raise ValueError("n_draws must be nonnegative.")
    inputs = root / "results/family_inputs"
    qc = eligible_genes(root, screen)
    gene_ids = qc.index.to_numpy(dtype=str)
    detection = qc[f"{screen}_detection_fraction"].to_numpy()
    log_cpm = np.log2(1 + qc[f"{screen}_control_cpm"].to_numpy())
    strata = matching_strata(gene_ids, detection, log_cpm)
    with np.load(root / f"results/random_family_inputs/{screen}.npz", allow_pickle=False) as cache:
        np.testing.assert_array_equal(cache["genes"], gene_ids)
        targets = cache["targets"]
        shifts = parent_shifts(cache)
    with np.load(inputs / f"{screen}.npz", allow_pickle=False) as frozen:
        np.testing.assert_array_equal(frozen["targets"], targets)
        programs = frozen["masked_panel_ids"]
        families = frozen["masked_families"]
        archived = np.concatenate([frozen["full_masked"][None], frozen["half_masked"].reshape(20, len(targets), -1)])
    members = pd.read_csv(inputs / f"{screen}-memberships.csv")
    members = members.loc[members.role.eq("family") & members.masked_input]
    panel = pd.Index(programs).get_indexer(members.program)
    marker = qc.index.get_indexer(members.stable_gene_id)
    if (min(panel) < 0 or min(marker) < 0 or members.duplicated(["program", "stable_gene_id"]).any()
            or not np.all(members.family == families[panel])):
        raise ValueError("Masked memberships disagree with registered axes.")
    sizes = np.bincount(panel, minlength=len(programs))
    if sizes.min() < 4:
        raise ValueError("A frozen auxiliary program has fewer than four eligible markers.")
    weight = 1.0 / sizes[panel]
    labels = np.unique(families)
    columns = {family: np.flatnonzero(families == family) for family in labels}
    member_rows = {family: np.flatnonzero(members.family == family) for family in labels}
    expression = np.ascontiguousarray(shifts.reshape(-1, len(gene_ids)).T)
    del shifts
    audit_dir.mkdir(parents=True, exist_ok=True)
    strata_index = np.empty(len(gene_ids), dtype=int)
    for i, group in enumerate(strata):
        strata_index[group] = i
    pd.DataFrame({"stable_gene_id": gene_ids, "stratum": strata_index, "control_detection": detection,
                  "control_log2_1p_cpm": log_cpm}).to_csv(audit_dir / f"{screen}-gene-strata.csv.gz", index=False,
                                                          compression={"method": "gzip", "mtime": 0})
    audit = []
    for draw in range(n_draws + 1):
        donor = marker_permutation(screen, draw, strata)
        remapped = donor[marker]
        kernel = sparse.csr_matrix((weight, (panel, remapped)), shape=(len(programs), len(gene_ids)))
        scores = (kernel @ expression).T.reshape(21, len(targets), len(programs))
        if draw == 0:
            np.testing.assert_allclose(scores, archived, rtol=0, atol=1e-12)
            del archived
        digest = hashlib.sha256(donor.tobytes()).hexdigest()
        fixed = (donor == np.arange(len(donor))).mean()
        for family in labels:
            rows = member_rows[family]
            source, replacement = marker[rows], remapped[rows]
            stats = {"draw": draw, "screen": screen, "family": family, "donor_hash": digest,
                     "universe_fixed_fraction": fixed, "membership_fixed_fraction": (source == replacement).mean(),
                     "panels": len(columns[family]), "marker_memberships": len(rows)}
            for key, covariate in (("detection", detection), ("log2_1p_cpm", log_cpm)):
                change = covariate[replacement] - covariate[source]
                panel_change = np.bincount(panel[rows], weights=weight[rows] * change,
                                           minlength=len(programs))[columns[family]]
                stats[key + "_marker_mean_abs_difference"] = np.abs(change).mean()
                stats[key + "_marker_p95_abs_difference"] = np.quantile(np.abs(change), .95)
                stats[key + "_panel_mean_difference"] = panel_change.mean()
                stats[key + "_panel_p95_abs_difference"] = np.quantile(np.abs(panel_change), .95)
            audit.append(stats)
            full = scores[0][:, columns[family]]
            halves = scores[1:].reshape(10, 2, len(targets), len(programs))[:, :, :, columns[family]]
            yield draw, family, full, halves
    pd.DataFrame(audit).to_csv(audit_dir / f"{screen}-matching.csv.gz", index=False,
                               compression={"method": "gzip", "mtime": 0})
