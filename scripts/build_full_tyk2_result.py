#!/usr/bin/env python3
"""Build a ten-row all-TYK2-JH2 preliminary result.

Unlike the conservative interim result, this output contains no legacy
P2Rank-pocket indole-diacid candidates.  It combines every generated analogue
that passes both GNINA and an automatically solved route with the three
experimentally active literature anchors whose routes are also solved.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from assemble_result import canonical_smiles, route_text


def load_scores(path: Path) -> dict[str, dict]:
    return {canonical_smiles(row["smiles"]): row for row in csv.DictReader(path.open(encoding="utf-8"))
            if not row.get("error") and row.get("cnn_affinity")}


def solved_rows(route_path: Path, scores: dict[str, dict], source: str) -> list[dict]:
    output = []
    for record in json.loads(route_path.read_text(encoding="utf-8"))["data"]:
        smiles = canonical_smiles(record["target"])
        if not record.get("is_solved") or smiles not in scores:
            continue
        output.append({"mol_smiles": smiles, "route": route_text(record), "source": source,
                       "cnn_affinity": float(scores[smiles]["cnn_affinity"]),
                       "cnn_score": float(scores[smiles]["cnn_score"]),
                       "steps": int(record["number_of_steps"])})
    output.sort(key=lambda row: (row["cnn_affinity"], row["cnn_score"]), reverse=True)
    return output


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--generated-routes", type=Path, required=True)
    parser.add_argument("--generated-gnina", type=Path, required=True)
    parser.add_argument("--literature-routes", type=Path, required=True)
    parser.add_argument("--literature-gnina", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    generated = solved_rows(args.generated_routes, load_scores(args.generated_gnina), "agent_generated")
    literature = solved_rows(args.literature_routes, load_scores(args.literature_gnina), "literature_anchor")
    rows = generated + literature
    if len(rows) != 10:
        raise RuntimeError(f"expected exactly 10 route-complete TYK2 candidates, got {len(rows)}")
    if len({row["mol_smiles"] for row in rows}) != 10:
        raise RuntimeError("duplicate molecules")
    for row in rows:
        product = row["route"].split(",")[-1].split(">>")[-1]
        if canonical_smiles(product) != row["mol_smiles"]:
            raise RuntimeError(f"route product mismatch: {row['mol_smiles']}")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=("mol_smiles", "route"), extrasaction="ignore")
        writer.writeheader(); writer.writerows(rows)
    audit = args.output.with_name("selection_audit.json")
    audit.write_text(json.dumps(rows, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"submitted": 10, "generated": len(generated), "literature": len(literature),
                      "mean_cnn_affinity": sum(row["cnn_affinity"] for row in rows) / 10,
                      "all_routes_solved": True}, indent=2))


if __name__ == "__main__":
    main()
