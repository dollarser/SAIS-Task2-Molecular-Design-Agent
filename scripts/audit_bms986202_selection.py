#!/usr/bin/env python3
"""Join primary-paper potency, corrected Boltz-2 scores, and AiZynth routes."""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

from rdkit import Chem


def canonical(smiles: str) -> str:
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        raise ValueError(f"invalid SMILES: {smiles}")
    return Chem.MolToSmiles(molecule, canonical=True, isomericSmiles=True)


def numeric_bound(value: str) -> float:
    return float(value.strip().lstrip("<>").strip())


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--panel", type=Path, required=True)
    parser.add_argument("--boltz", type=Path, required=True)
    parser.add_argument("--routes", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    panel = [row for row in csv.DictReader(args.panel.open(encoding="utf-8")) if row["variant"] == "h3"]
    boltz = {
        canonical(row["smiles"]): row
        for row in csv.DictReader(args.boltz.open(encoding="utf-8"))
        if row["status"] == "ok"
    }
    route_payload = json.loads(args.routes.read_text(encoding="utf-8"))
    route_rows = route_payload["data"] if isinstance(route_payload, dict) else []
    routes = {canonical(row["target"]): row for row in route_rows}

    output = []
    for row in panel:
        smiles = canonical(row["smiles"])
        score = boltz.get(smiles, {})
        route = routes.get(smiles, {})
        ic50_nm = numeric_bound(row["tyk2_jh2_ic50_nm"])
        precursors = int(route.get("number_of_precursors", 0))
        stock = int(route.get("number_of_precursors_in_stock", 0))
        output.append(
            {
                "compound": row["compound"],
                "smiles": smiles,
                "tyk2_jh2_ic50_nm_bound": ic50_nm,
                "experimental_pic50": round(9.0 - math.log10(ic50_nm), 4),
                "boltz_binder_probability": score.get("affinity_probability_binary1", ""),
                "boltz_reward_raw": score.get("boltz_reward_raw", ""),
                "aizynth_solved": bool(route.get("is_solved")),
                "route_steps": route.get("number_of_steps", ""),
                "stock_fraction": (stock / precursors) if precursors else 0.0,
                "qed": row["qed"],
                "sa": row["sa"],
                "pains": row["pains"],
            }
        )
    output.sort(
        key=lambda row: (
            not row["aizynth_solved"],
            row["tyk2_jh2_ic50_nm_bound"],
            -float(row["boltz_reward_raw"] or -1),
            int(row["route_steps"] or 99),
        )
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=output[0].keys())
        writer.writeheader()
        writer.writerows(output)
    print(f"audited {len(output)} candidates; solved={sum(row['aizynth_solved'] for row in output)}")


if __name__ == "__main__":
    main()
