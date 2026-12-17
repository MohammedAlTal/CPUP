import csv
import hashlib
from pathlib import Path


def verify_submission_files(root):
    """Verify every indexed submission file and identify the manifest used in place of Git."""
    root = Path(root).resolve()
    manifest = root / "CONTENTS.csv"
    if not manifest.is_file():
        raise ValueError("The extracted course submission must contain CONTENTS.csv.")
    names = set()
    with manifest.open(newline="", encoding="utf-8") as rows:
        for row in csv.DictReader(rows):
            name = row["path"]
            path = (root / name).resolve()
            if not path.is_relative_to(root) or name in names or not path.is_file():
                raise ValueError(f"Missing or invalid submission file: {name}")
            with path.open("rb") as data:
                if hashlib.file_digest(data, "sha256").hexdigest() != row["sha256"]:
                    raise ValueError(f"Submission checksum differs: {name}")
            names.add(name)
    if not {"mkd/manuscript/course-report.md", "src/cdse_panel/manuscript_replay/replay_manuscript.py",
            "results/manuscript_replay/receipt.json"} <= names:
        raise ValueError("The manifest does not identify the course submission.")
    return {"git_commit": None, "clean_checkout": False, "course_submission_files_verified": len(names),
            "submission_manifest_sha256": hashlib.sha256(manifest.read_bytes()).hexdigest()}
