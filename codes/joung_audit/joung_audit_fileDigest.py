import hashlib
from pathlib import Path


def file_digest(path: Path) -> str:
    """Hash an opaque source artifact in bounded chunks to identify the downloaded bytes."""
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()
