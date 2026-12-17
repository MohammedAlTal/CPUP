from collections import Counter

import pandas as pd


def program_coverage(features, markers, cohort):
    """Map complete primary programs by unique version-stripped stable gene identifier."""
    ids = [gene.split('.')[0] for gene in features]
    counts = Counter(ids)
    position = {gene: i for i, gene in enumerate(ids) if counts[gene] == 1}
    coverage, panels = [], {}
    for program, members in markers.groupby('program_id', sort=True):
        genes = members.stable_gene_id.tolist()
        absent = [gene for gene in genes if counts[gene] == 0]
        ambiguous = [gene for gene in genes if counts[gene] > 1]
        coverage.append(dict(cohort=cohort, program=program, expected=len(genes),
                             unique_matches=len(genes)-len(absent)-len(ambiguous),
                             missing_ids='|'.join(absent), ambiguous_ids='|'.join(ambiguous)))
        if not absent and not ambiguous:
            panels[program] = [position[gene] for gene in genes]
    return panels, pd.DataFrame(coverage)
