#!/usr/bin/env python3
"""Export a deterministic, measured shortlist from a docking CSV."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--count", type=int, default=12)
    parser.add_argument("--score-field", default="vina_affinity")
    parser.add_argument("--smiles-field", default="smiles")
    parser.add_argument("--descending", action="store_true")
    parser.add_argument("--preserve-input", action="store_true", help="do not require or sort by a score field")
    args = parser.parse_args()
    rows = list(csv.DictReader(args.input.open(encoding="utf-8")))
    if not args.preserve_input:
        rows = [row for row in rows if row.get(args.score_field) not in ("", None)]
        rows.sort(key=lambda row: float(row[args.score_field]), reverse=args.descending)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    if any(not row.get(args.smiles_field) for row in rows):
        raise ValueError(f"missing SMILES field {args.smiles_field!r}")
    args.output.write_text("\n".join(row[args.smiles_field] for row in rows[:args.count]) + "\n", encoding="utf-8")
    print({"input": len(rows), "exported": min(len(rows), args.count),
           "score_field": None if args.preserve_input else args.score_field,
           "best_score": None if args.preserve_input else rows[0][args.score_field]})


if __name__ == "__main__":
    main()
