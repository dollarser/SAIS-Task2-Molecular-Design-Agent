#!/usr/bin/env python3
"""Create a residue-complete 10 A pocket file for TargetDiff/Pocket2Mol trials."""
from __future__ import annotations

import argparse
import math
from collections import defaultdict
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--center", type=float, nargs=3, required=True)
    parser.add_argument("--radius", type=float, default=10.0)
    args = parser.parse_args()
    residues: dict[tuple[str, str, str], list[str]] = defaultdict(list)
    close: set[tuple[str, str, str]] = set()
    for line in args.input.read_text(encoding="utf-8").splitlines(keepends=True):
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        key = (line[21], line[22:26], line[26])
        residues[key].append(line)
        x, y, z = (float(line[start:end]) for start, end in ((30, 38), (38, 46), (46, 54)))
        if math.dist((x, y, z), args.center) <= args.radius:
            close.add(key)
    selected = [line for key in sorted(close) for line in residues[key]]
    if not selected:
        raise ValueError("no atom lies within requested pocket radius")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text("".join(selected) + "END\n", encoding="utf-8")
    print({"residues": len(close), "atoms": len(selected), "output": str(args.output)})


if __name__ == "__main__":
    main()
