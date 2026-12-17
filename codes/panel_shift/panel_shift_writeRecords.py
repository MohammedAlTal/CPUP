"""Write one deterministic review table."""
import csv
from pathlib import Path


def write_records(path: Path, rows: list[dict]) -> None:
    """Write named fields in their declared order."""
    if not rows:
        raise ValueError(f"No records for {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
