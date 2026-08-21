#!/usr/bin/env python3
"""Run AiZynthFinder while isolating this project from unrelated Torch builds."""
from __future__ import annotations

import sys
from pathlib import Path


# The shared scientific environment appends an unrelated TorchVision build via
# a .pth file.  AiZynthFinder does not require it, and removing only that path
# before its imports restores the tested local retrosynthesis stack.
sys.path = [path for path in sys.path if "waylens_collision_detection/.venv" not in path]

from aizynthfinder.interfaces.aizynthcli import main  # noqa: E402


if __name__ == "__main__":
    if "--output" in sys.argv:
        output_index = sys.argv.index("--output") + 1
        if output_index >= len(sys.argv):
            raise ValueError("--output requires a path")
        Path(sys.argv[output_index]).expanduser().parent.mkdir(parents=True, exist_ok=True)
    main()
