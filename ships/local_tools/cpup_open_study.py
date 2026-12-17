"""Open a private working copy for a notebook launched from the organized checkout."""
import atexit
import os
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory


def open_study(checkout):
    """Keep a separate snapshot alive for the kernel and use it for relative paths."""
    checkout = Path(checkout).resolve()
    materialize = runpy.run_path(str(checkout / "ships/local_tools/cpup_run_study.py"))["materialize"]
    temporary = TemporaryDirectory(prefix="cpup-notebook-")
    try:
        workspace = materialize(checkout, Path(temporary.name) / "study")
        os.chdir(workspace)
    except BaseException:
        temporary.cleanup()
        raise
    atexit.register(temporary.cleanup)
    return workspace
