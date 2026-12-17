import json
from pathlib import Path

import pandas as pd


def read_candidate_programs(atlas_path: Path) -> pd.DataFrame:
    """Read the six K562 dictionary entries and list their marker genes in source order."""
    dictionary = json.loads(Path(atlas_path).read_text(encoding="utf-8"))["PROGRAMS_K562"]
    rows = []
    for program_id in ("P2", "P5", "P6", "P7", "P9", "P11"):
        entry = dictionary[program_id]
        genes = entry["genes"]
        if not genes or len(set(genes)) != len(genes):
            raise ValueError(f"{program_id} has an empty or duplicated marker list")
        for gene in genes:
            rows.append((program_id, entry["name"], gene))
    return pd.DataFrame(rows, columns=["program_id", "program_name", "marker"])
