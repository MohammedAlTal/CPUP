import gzip
import tarfile

import numpy as np
import pandas as pd

from ..cohort_audit_column import cohort_audit_column


def wessels_feature_axis(handle, archive):
    """Match the locally audited H5AD against the public first-lane GEO feature annotations."""
    with tarfile.open(archive, "r|gz") as package:
        for member in package:
            if member.name.endswith(".GEXGDO1.features.tsv.gz"):
                with gzip.GzipFile(fileobj=package.extractfile(member)) as stream:
                    features = pd.read_csv(stream, sep="\t", names=["feature_id", "gene", "type"])
                break
        else:
            raise ValueError("Wessels GEO archive lacks the lane 1 expression feature list.")
    local = cohort_audit_column(handle, "var/gene_symbol")
    renamed = features.gene.where(~features.gene.duplicated(), features.gene + "-1")
    human = features.feature_id.str.fullmatch(r"ENSG[0-9]+")
    if not np.array_equal(renamed.to_numpy(), local) or not np.array_equal(np.flatnonzero(human), np.arange(20631)):
        raise ValueError("Wessels GEO and local feature axes disagree.")
    return features.loc[human, ["feature_id", "gene"]]
