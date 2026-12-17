import os
import sys
from pathlib import Path


def record_input_reads(root):
    """Record data and reference files actually opened by the replay in the selected checkout."""
    reads = set()
    prefix = str(root) + os.sep

    def capture(event, args):
        if event != "open" or not isinstance(args[0], str):
            return
        path = os.path.realpath(args[0])
        if path.startswith(prefix):
            local = Path(path[len(prefix):])
            if local.parts[0] in {"results", "data"}:
                if args[2] & (os.O_WRONLY | os.O_RDWR):
                    raise ValueError(f"Replay attempted to modify the input checkout: {local}")
                reads.add(local.as_posix())

    sys.addaudithook(capture)
    return reads
