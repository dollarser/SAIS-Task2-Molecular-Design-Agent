#!/usr/bin/env python3
"""Replace one weak generated TYK2 candidate with one fully routed anchor."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from assemble_result import canonical_smiles, route_text


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--baseline-csv", type=Path, required=True)
    parser.add_argument("--baseline-audit", type=Path, required=True)
    parser.add_argument("--literature-csv", type=Path, required=True)
    parser.add_argument("--anchor-routes", type=Path, required=True)
    parser.add_argument("--compound", default="9")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    baseline = list(csv.DictReader(args.baseline_csv.open(encoding="utf-8")))
    audit = json.loads(args.baseline_audit.read_text(encoding="utf-8"))
    if len(baseline) != len(audit) or len(baseline) != 10:
        raise RuntimeError("baseline CSV/audit mismatch")
    generated = [(idx, row) for idx, row in enumerate(audit)
                 if row.get("source") == "agent_generated"]
    remove_idx, removed = min(generated, key=lambda item: float(item[1]["cnn_affinity"]))

    literature = {row["Compound"]: row for row in
                  csv.DictReader(args.literature_csv.open(encoding="utf-8"))}
    anchor_row = literature[args.compound]
    anchor_smiles = canonical_smiles(anchor_row["SMILES"])
    records = {canonical_smiles(row["target"]): row for row in
               json.loads(args.anchor_routes.read_text(encoding="utf-8"))["data"]}
    record = records[anchor_smiles]
    if not record.get("is_solved"):
        raise RuntimeError("anchor route is not fully solved")
    if int(record.get("number_of_precursors", 0)) < 1:
        raise RuntimeError("anchor route has no terminal precursors")
    if int(record["number_of_precursors_in_stock"]) != int(record["number_of_precursors"]):
        raise RuntimeError("anchor terminal stock coverage is not 100%")
    anchor = {"mol_smiles": anchor_smiles, "route": route_text(record)}

    output_rows = [row for idx, row in enumerate(baseline) if idx != remove_idx]
    output_rows.insert(remove_idx, anchor)
    if len(output_rows) != 10 or len({canonical_smiles(row["mol_smiles"])
                                     for row in output_rows}) != 10:
        raise RuntimeError("expected ten unique output molecules")
    for row in output_rows:
        product = row["route"].split(",")[-1].split(">>")[-1]
        if canonical_smiles(product) != canonical_smiles(row["mol_smiles"]):
            raise RuntimeError(f"final product mismatch: {row['mol_smiles']}")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=("mol_smiles", "route"))
        writer.writeheader()
        writer.writerows(output_rows)
    selection = {
        "baseline_rows_preserved": 9,
        "removed": removed,
        "added": {
            "compound": args.compound,
            "mol_smiles": anchor_smiles,
            "binding_ic50_uM": anchor_row["TYK2 JH2 binding (IC50 uM)"],
            "route_tree_depth": int(record["number_of_steps"]),
            "forward_reactions": len(anchor["route"].split(",")),
            "terminal_precursors": int(record["number_of_precursors"]),
            "terminal_precursors_in_stock": int(record["number_of_precursors_in_stock"]),
        },
    }
    args.output.with_name("selection_audit.json").write_text(
        json.dumps(selection, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(selection, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
