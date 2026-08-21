#!/usr/bin/env python3
"""Merge checkpointed GNINA score shards and reject duplicate indices."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--shard", type=Path, action="append", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows = []
    seen = set()
    for path in args.shard:
        for row in csv.DictReader(path.open(encoding="utf-8")):
            index = int(row["index"])
            if index in seen:
                raise ValueError(f"duplicate GNINA index {index}")
            seen.add(index)
            rows.append(row)
    rows.sort(key=lambda row: int(row["index"]))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print(f"merged {len(rows)} GNINA rows from {len(args.shard)} shards")


if __name__ == "__main__":
    main()
