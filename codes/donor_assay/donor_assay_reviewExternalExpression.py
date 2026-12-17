"""Summarize external drug wells and donor aggregates from the two declared expression files."""
import argparse
import hashlib
import json
from pathlib import Path

import h5py
import pandas as pd

from .drug_well_departures import drug_well_departures
from .immune_donor_scores import immune_donor_scores


def review_external_expression(root, output):
    """Rebuild coverage, well-level drug departures and aggregated immune-cohort results."""
    root, output = Path(root),Path(output)
    output.mkdir(parents=True,exist_ok=True)
    inputs = root/'data/h5ad'
    markers = pd.read_csv(root/'results/shared_panel_freeze/markers.csv')
    register = pd.read_csv(root/'results/shared_panel_freeze/endpoints.csv')
    markers = markers.loc[markers.program_id.isin(register.loc[register.role.eq('primary'),'program_id'])]
    if markers.program_id.nunique()!=32 or markers.stable_gene_id.nunique()!=749:
        raise ValueError('Unexpected primary marker registry.')
    support = pd.read_csv(root/'results/cohort_audit/external-pair-support.csv')
    eligible = support.loc[support.dataset.eq('combosciplex') & support.eligible]
    if len(eligible)!=7:
        raise ValueError('Expected seven A549 name-matched drug pairs.')
    with h5py.File(inputs/'combosciplex.h5ad','r') as file:
        drug_cover,wells,pairs = drug_well_departures(file,markers,eligible)
    with h5py.File(inputs/'stephenson_2021_subsampled.h5ad','r') as file:
        immune_cover,sites,contrasts,scale = immune_donor_scores(file,markers)
    for name,table in [('panel-coverage',pd.concat([drug_cover,immune_cover])),
                       ('drug-wells',wells),('drug-pair-programs',pairs),('immune-site-support',sites),
                       ('immune-site-contrasts',contrasts)]:
        table.to_csv(output/(name+'.csv'),index=False,float_format='%.9g')
    digests = {}
    for name in ['combosciplex.h5ad','stephenson_2021_subsampled.h5ad']:
        with (inputs/name).open('rb') as stream:
            digests[name] = hashlib.file_digest(stream,'sha256').hexdigest()
    receipt = dict(immune_expression=scale, input_sha256=digests,
                   drug_programs_complete=drug_cover.unique_matches.eq(drug_cover.expected).sum().item(),
                   immune_programs_complete=immune_cover.unique_matches.eq(immune_cover.expected).sum().item())
    (output/'manifest.json').write_text(json.dumps(receipt,indent=2)+'\n')


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--root',default='.')
    cli.add_argument('--output',default='results/external_expression')
    args = cli.parse_args()
    review_external_expression(args.root,args.output)
