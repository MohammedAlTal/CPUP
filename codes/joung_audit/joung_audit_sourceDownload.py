import os
from pathlib import Path
import subprocess

from .file_digest import file_digest


def source_download(url: str, destination: Path, expected_digest: str) -> Path:
    """Cache one exact published input and reject any file with a different SHA-256."""
    if not destination.exists():
        destination.parent.mkdir(parents=True, exist_ok=True)
        partial = destination.with_name(destination.name + ".partial")
        subprocess.run(
            ["curl", "--fail", "--silent", "--show-error", "--location", "--retry", "3",
             "--continue-at", "-", "--output", str(partial), url], check=True,
        )
        if file_digest(partial) != expected_digest:
            raise ValueError(f"Source digest mismatch for {partial}. Check the published file.")
        os.replace(partial, destination)
    elif file_digest(destination) != expected_digest:
        raise ValueError(f"Source digest mismatch for {destination}")
    return destination
