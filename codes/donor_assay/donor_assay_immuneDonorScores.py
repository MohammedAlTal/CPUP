import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

from ..cohort_audit_column import cohort_audit_column
from .program_coverage import program_coverage


def immune_donor_scores(handle, markers):
    """Summarize one RNA program in supported day-zero monocyte groups without exporting participant rows."""
    names = ['Site', 'Status', 'patient_id', 'Collection_Day', 'cell_type']
    meta = pd.DataFrame({k: cohort_audit_column(handle,'obs/'+k) for k in names})
    panels, coverage = program_coverage(cohort_audit_column(handle,'var/gene_id'), markers,'stephenson')
    complete = 'glycolytic_enzymes' in panels
    monocytes = meta.cell_type.eq('CD14-positive monocyte')
    d0 = meta.Collection_Day.eq('D0')
    supported = meta.Status.isin(['Healthy','Covid'])
    strata = meta.loc[d0 & monocytes & supported].groupby(['Site','Status','patient_id']).size()
    included = strata[strata.ge(20)]
    counts = included.groupby(level=['Site','Status']).size()
    records = []
    for (site,status),group in meta.groupby(['Site','Status']):
        selected = group.loc[monocytes[group.index] & d0[group.index]]
        records.append(dict(site=site,status=status,n_all_donors=group.patient_id.nunique(),n_all_cells=len(group),
                            n_day0_monocyte_donors=selected.patient_id.nunique(),n_day0_monocytes=len(selected),
                            n_donors_with_20=int(counts.get((site,status),0))))
    audit = pd.DataFrame(records)
    program = 'glycolytic_enzymes'
    columns = ['site','program','n_healthy','n_disease','healthy_median','disease_median','difference']
    data = handle['X']
    if 'log1p' not in handle['uns'] or data.attrs['encoding-type'] != 'csr_matrix':
        raise ValueError('Expression scale or storage differs from the registered processed file.')
    offsets = data['indptr'][:]
    n_cells,n_genes = data.attrs['shape']
    score = np.zeros(n_cells)
    minimum, maximum, noninteger, n_values = np.inf, -np.inf, 0, 0
    for first in range(0,n_cells,1024):
        last = min(first+1024,n_cells)
        span = slice(offsets[first], offsets[last])
        values = data['data'][span]
        if not np.isfinite(values).all():
            raise ValueError('Nonfinite immune expression matrix.')
        minimum = min(minimum,values.min())
        maximum = max(maximum,values.max())
        noninteger += np.count_nonzero(np.abs(np.rint(values)-values)>1e-6)
        n_values += len(values)
        if complete:
            indices = data['indices'][span]
            chunk = csr_matrix((values,indices,offsets[first:last+1]-offsets[first]),shape=(last-first,n_genes))
            score[first:last] = np.asarray(chunk[:,panels[program]].mean(axis=1)).ravel()
    scale_ok = minimum >= 0 and noninteger > 0
    scale = dict(cells=int(n_cells),genes=int(n_genes),unique_donors=int(meta.patient_id.nunique()),
                 layers=list(handle['layers']),log1p_metadata=True,minimum_stored_value=float(minimum),
                 maximum_stored_value=float(maximum),noninteger_fraction=float(noninteger/n_values),
                 known_library_size=False)
    contrasts = []
    if complete and scale_ok and len(included):
        subset = meta.loc[d0 & monocytes & supported].assign(score=score[d0 & monocytes & supported])
        means = subset.groupby(['Site','Status','patient_id']).score.mean().loc[included.index]
        for site in sorted(meta.Site.unique()):
            if min(counts.get((site,k),0) for k in ['Healthy','Covid']) < 5:
                continue
            healthy = means.loc[site,'Healthy']
            disease = means.loc[site,'Covid']
            if set(healthy.index) & set(disease.index):
                raise ValueError('A donor appears in both status groups at this site.')
            contrasts.append(dict(site=site,program=program,n_healthy=len(healthy),n_disease=len(disease),
                                  healthy_median=healthy.median(),disease_median=disease.median(),
                                  difference=disease.median()-healthy.median()))
    return coverage, audit, pd.DataFrame(contrasts,columns=columns), scale
