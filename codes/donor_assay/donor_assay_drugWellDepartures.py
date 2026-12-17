import numpy as np
import pandas as pd

from ..cohort_audit_column import cohort_audit_column
from ..cohort_audit_counts import cohort_audit_counts
from .program_coverage import program_coverage


def drug_well_departures(handle, markers, eligible):
    """Calculate four-condition contrasts of equal-weight well scores for name-matched drug pairs."""
    get = lambda key: cohort_audit_column(handle, key)
    panels, coverage = program_coverage(get('var/id'), markers, 'combosciplex')
    data = handle['layers/counts']
    if data.attrs['encoding-type'] != 'csc_matrix':
        raise ValueError('The frozen drug count layer requires sparse columns.')
    libraries, _ = cohort_audit_counts(data)
    np.testing.assert_array_equal(libraries, handle['obs/total_counts'][:])
    meta = pd.DataFrame({'condition': get('obs/condition'), 'well': get('obs/Well')})
    if meta.groupby('condition').well.nunique().ne(3).any() or meta.groupby('well').condition.nunique().ne(1).any():
        raise ValueError('Expected three exclusive wells per condition.')
    well_ids, well_idx = np.unique(meta.well, return_inverse=True)
    per_well = np.bincount(well_idx, weights=libraries)
    offsets, rows, values = data['indptr'][:], data['indices'], data['data']
    well_markers = {}
    for gene in sorted({idx for group in panels.values() for idx in group}):
        section = slice(offsets[gene], offsets[gene+1])
        counts = np.bincount(well_idx[rows[section]], weights=values[section], minlength=len(per_well))
        well_markers[gene] = np.log2(1e6 * counts / per_well + .05)
    frame = pd.DataFrame({k: np.mean([well_markers[i] for i in inds], axis=0) for k, inds in panels.items()},
                         index=well_ids)
    frame.index.name = 'well'
    frame['condition'] = meta.drop_duplicates('well').set_index('well').condition
    wells = frame.reset_index().melt(id_vars=['well','condition'], var_name='program', value_name='mean_log2_cpm')
    grouped = frame.groupby('condition')
    means = grouped.mean()
    records = []
    included_arms = set()
    for pair in eligible.itertuples():
        double = pair.target_a + '+' + pair.target_b
        if double not in means.index:
            double = pair.target_b + '+' + pair.target_a
        arms = [double, 'control+' + pair.target_a, 'control+' + pair.target_b, 'control+control']
        included_arms.update(arms)
        signs = [1, -1, -1, 1]
        full = sum(sign * means.loc[arm] for sign, arm in zip(signs, arms))
        deletes = []
        for sign, arm in zip(signs, arms):
            raw = grouped.get_group(arm).loc[:,list(panels)].to_numpy()
            deleted = (raw.sum(axis=0)-raw)/(len(raw)-1)
            deletes.append(full.to_numpy() + sign*(deleted-means.loc[arm].to_numpy()))
        deletes = np.concatenate(deletes)
        for j, program in enumerate(means.columns):
            baseline = means.loc[arms[3],program]
            records.append(dict(drug_a=pair.target_a,drug_b=pair.target_b,program=program,
                measured=means.loc[double,program]-baseline,single_a=means.loc[arms[1],program]-baseline,
                single_b=means.loc[arms[2],program]-baseline,departure=full[program],
                omission_min=deletes[:,j].min(),omission_max=deletes[:,j].max()))
    return coverage, wells.loc[wells.condition.isin(included_arms)], pd.DataFrame(records)
