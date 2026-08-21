#!/usr/bin/env python3
"""Rank the full measured BMS-986202 SAR panel with auditable score proxies."""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

from rdkit import Chem

from assemble_result import route_text


def canonical(smiles: str) -> str:
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        raise ValueError(smiles)
    return Chem.MolToSmiles(molecule, canonical=True, isomericSmiles=True)


def numeric_bound(value: str) -> float:
    return float(value.strip().lstrip("<>").strip())


def scale(values: list[float], value: float, higher_is_better: bool = True) -> float:
    low, high = min(values), max(values)
    normalized = 1.0 if low == high else (value - low) / (high - low)
    return normalized if higher_is_better else 1.0 - normalized


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--panel", type=Path, required=True)
    parser.add_argument("--boltz", type=Path, required=True)
    parser.add_argument("--routes", type=Path, required=True)
    parser.add_argument("--gnina", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    panel = [row for row in csv.DictReader(args.panel.open(encoding="utf-8")) if row["variant"] == "h3"]
    boltz = {
        canonical(row["smiles"]): row
        for row in csv.DictReader(args.boltz.open(encoding="utf-8"))
        if row["status"] == "ok"
    }
    route_records = json.loads(args.routes.read_text(encoding="utf-8"))["data"]
    routes = {canonical(row["target"]): row for row in route_records}
    gnina = {}
    if args.gnina:
        gnina = {
            canonical(row["smiles"]): row
            for row in csv.DictReader(args.gnina.open(encoding="utf-8"))
            if not row.get("error") and row.get("cnn_affinity")
        }

    joined = []
    for row in panel:
        smiles = canonical(row["smiles"])
        route = routes.get(smiles, {})
        score = boltz.get(smiles, {})
        ic50 = numeric_bound(row["tyk2_jh2_ic50_nm"])
        reactions = len(route_text(route).split(",")) if route.get("is_solved") else 99
        precursors = int(route.get("number_of_precursors", 0))
        in_stock = int(route.get("number_of_precursors_in_stock", 0))
        joined.append(
            {
                "compound": int(row["compound"]),
                "smiles": smiles,
                "ic50_nm_bound": ic50,
                "pic50": 9.0 - math.log10(ic50),
                "boltz_probability": float(score.get("affinity_probability_binary1") or 0),
                "boltz_reward": float(score.get("boltz_reward_raw") or 0),
                "gnina_affinity": float(gnina.get(smiles, {}).get("cnn_affinity") or 0),
                "route_solved": bool(route.get("is_solved")),
                "route_reactions": reactions,
                "stock_fraction": in_stock / precursors if precursors else 0.0,
                "qed": float(row["qed"]),
                "sa": float(row["sa"]),
            }
        )

    pic50s = [row["pic50"] for row in joined]
    rewards = [row["boltz_reward"] for row in joined]
    reaction_counts = [row["route_reactions"] for row in joined if row["route_solved"]]
    gnina_values = [row["gnina_affinity"] for row in joined if row["gnina_affinity"]]
    for row in joined:
        experimental = scale(pic50s, row["pic50"])
        structure = scale(rewards, row["boltz_reward"])
        if row["gnina_affinity"] and gnina_values:
            binding = 0.55 * experimental + 0.30 * structure + 0.15 * scale(gnina_values, row["gnina_affinity"])
        else:
            binding = 0.65 * experimental + 0.35 * structure
        economy = scale(reaction_counts, row["route_reactions"], higher_is_better=False) if row["route_solved"] else 0.0
        route_proxy = 0.65 * row["stock_fraction"] + 0.35 * economy
        sa_proxy = max(0.0, min(1.0, (10.0 - row["sa"]) / 9.0))
        row.update(
            {
                "binding_proxy": binding,
                "route_proxy": route_proxy,
                "score_proxy": 0.56 * binding + 0.30 * route_proxy + 0.07 + 0.07 * sa_proxy,
            }
        )

    joined.sort(key=lambda row: row["score_proxy"], reverse=True)
    mandatory = {7, 12, 29}
    selected = [row for row in joined if row["compound"] in mandatory]
    selected.extend(row for row in joined if row["compound"] not in mandatory)
    selected_compounds = {row["compound"] for row in selected[:10]}
    for row in joined:
        row["selected"] = row["compound"] in selected_compounds

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=joined[0].keys())
        writer.writeheader()
        writer.writerows(joined)
    print(json.dumps({"ranked": len(joined), "selected": sorted(selected_compounds)}, indent=2))


if __name__ == "__main__":
    main()
