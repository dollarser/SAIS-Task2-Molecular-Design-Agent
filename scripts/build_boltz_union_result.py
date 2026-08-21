#!/usr/bin/env python3
"""Build an exploratory submission from route-valid sets ranked by Boltz-2."""
from __future__ import annotations

import argparse
import csv
import json
import zipfile
from pathlib import Path

from rdkit import Chem


def canonical(smiles: str) -> str:
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        raise ValueError(f"invalid SMILES: {smiles}")
    return Chem.MolToSmiles(molecule, canonical=True, isomericSmiles=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidate", type=Path, action="append", required=True)
    parser.add_argument("--scores", type=Path, required=True)
    parser.add_argument("--base-log", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    score_rows = list(csv.DictReader(args.scores.open(encoding="utf-8")))
    scores = {
        canonical(row["smiles"]): float(row["boltz_reward_raw"])
        for row in score_rows
        if row["status"] == "ok"
    }
    candidates: dict[str, dict[str, str]] = {}
    sources: dict[str, str] = {}
    for path in args.candidate:
        for row in csv.DictReader(path.open(encoding="utf-8")):
            key = canonical(row["mol_smiles"])
            candidates.setdefault(key, {"mol_smiles": key, "route": row["route"]})
            sources.setdefault(key, str(path))

    ranked = sorted(
        (row for key, row in candidates.items() if key in scores),
        key=lambda row: scores[row["mol_smiles"]],
        reverse=True,
    )[:10]
    if len(ranked) != 10:
        raise RuntimeError(f"expected 10 scored route-valid molecules, found {len(ranked)}")
    for row in ranked:
        final_product = row["route"].split(",")[-1].split(">>")[-1]
        if canonical(final_product) != row["mol_smiles"]:
            raise RuntimeError(f"final product mismatch: {row['mol_smiles']}")

    payload = args.output / "payload"
    payload.mkdir(parents=True, exist_ok=True)
    with (payload / "result.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["mol_smiles", "route"])
        writer.writeheader()
        writer.writerows(ranked)

    audit = {
        "event": "boltz_union_selection",
        "policy": "top 10 Boltz-2 reward among the union of previously route-valid sets",
        "rows": [
            {
                "rank": index + 1,
                "mol_smiles": row["mol_smiles"],
                "boltz_reward_raw": scores[row["mol_smiles"]],
                "route_source": sources[row["mol_smiles"]],
            }
            for index, row in enumerate(ranked)
        ],
        "mean_boltz_reward_raw": sum(scores[row["mol_smiles"]] for row in ranked) / len(ranked),
        "final_product_match": "PASS",
    }
    with (payload / "result.log").open("w", encoding="utf-8") as handle:
        handle.write(args.base_log.read_text(encoding="utf-8", errors="replace"))
        handle.write("\n" + json.dumps(audit, ensure_ascii=False) + "\n")
    (args.output / "selection_audit.json").write_text(
        json.dumps(audit, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    with zipfile.ZipFile(args.output / "5_result.zip", "w", zipfile.ZIP_DEFLATED) as archive:
        archive.write(payload / "result.csv", "result.csv")
        archive.write(payload / "result.log", "result.log")
    print(json.dumps(audit, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
