import gzip
from pathlib import Path

import pandas as pd


def geo_samples(soft_file: Path) -> pd.DataFrame:
    """Read only sample metadata records and classify deposited library types."""
    samples = []
    sample = None
    fields = {
        "!Sample_title": "sample_title",
        "!Sample_source_name_ch1": "source",
        "!Sample_description": "sample_description",
        "!Sample_supplementary_file_1": "supplementary_url",
    }
    with gzip.open(soft_file, "rt", encoding="utf-8") as records:
        for entry in records:
            label, _, value = entry.strip().partition(" = ")
            if label.startswith("^"):
                sample = {"accession": value} if label == "^SAMPLE" else None
                if sample is not None:
                    samples.append(sample)
            elif sample is not None and label in fields:
                sample[fields[label]] = value
            elif sample is not None and label == "!Sample_characteristics_ch1":
                key, _, info = value.partition(": ")
                sample[key.replace(" ", "_")] = info
    frame = pd.DataFrame(samples)
    frame["library_role"] = frame.sample_title.map(
        lambda title: "ORF assignment amplicons" if "_TFmap_" in title else
        "RNA sequencing" if "_combinatorial_" in title else "unknown"
    )
    return frame.sort_values("accession").reset_index(drop=True)
