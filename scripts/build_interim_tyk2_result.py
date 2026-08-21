#!/usr/bin/env python3
"""Build the first score-oriented TYK2 preliminary result.

Three literature-anchored, automatically solved TYK2-JH2 leads replace the
three weakest corrected-pocket candidates in the last scoreable submission.
The remaining seven retain their already validated routes so sample coverage
does not regress while the next analogue campaign is still running.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from assemble_result import canonical_smiles, route_text


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--literature-routes", type=Path, required=True)
    parser.add_argument("--literature-gnina", type=Path, required=True)
    parser.add_argument("--previous-result", type=Path, required=True)
    parser.add_argument("--previous-gnina", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    route_records = json.loads(args.literature_routes.read_text(encoding="utf-8"))["data"]
    solved = {canonical_smiles(row["target"]): route_text(row) for row in route_records if row.get("is_solved")}
    literature_scores = [row for row in csv.DictReader(args.literature_gnina.open(encoding="utf-8"))
                         if not row.get("error") and canonical_smiles(row["smiles"]) in solved]
    literature_scores.sort(key=lambda row: float(row["cnn_affinity"]), reverse=True)
    literature = [{"mol_smiles": canonical_smiles(row["smiles"]),
                   "route": solved[canonical_smiles(row["smiles"])]} for row in literature_scores[:3]]

    prior_routes = {canonical_smiles(row["mol_smiles"]): row["route"]
                    for row in csv.DictReader(args.previous_result.open(encoding="utf-8"))}
    prior_scores = [row for row in csv.DictReader(args.previous_gnina.open(encoding="utf-8"))
                    if not row.get("error") and canonical_smiles(row["smiles"]) in prior_routes]
    prior_scores.sort(key=lambda row: float(row["cnn_affinity"]), reverse=True)
    previous = [{"mol_smiles": canonical_smiles(row["smiles"]),
                 "route": prior_routes[canonical_smiles(row["smiles"])]} for row in prior_scores[:7]]
    rows = literature + previous
    if len(rows) != 10 or len({row["mol_smiles"] for row in rows}) != 10:
        raise RuntimeError("expected ten unique candidates")
    for row in rows:
        final_product = row["route"].split(",")[-1].split(">>")[-1]
        if canonical_smiles(final_product) != row["mol_smiles"]:
            raise RuntimeError(f"final product mismatch for {row['mol_smiles']}")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=("mol_smiles", "route"))
        writer.writeheader(); writer.writerows(rows)
    print(json.dumps({"submitted": len(rows), "literature_solved": len(literature),
                      "previous_route_safe": len(previous), "final_product_match": True}, indent=2))


if __name__ == "__main__":
    main()
