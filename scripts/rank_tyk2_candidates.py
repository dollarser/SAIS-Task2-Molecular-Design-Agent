#!/usr/bin/env python3
"""Rank TYK2 candidates using preliminary-round score priorities.

The competition does not publish the complete evaluator formula.  The proxy
weights below are inferred from the public leaderboard columns:
0.7 molecule + 0.3 route, with the molecule score behaving as
0.8 binding + 0.1 validity + 0.1 SA.  Consequently this script retains every
candidate and records each component instead of imposing hidden hard gates.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import Descriptors, QED
from rdkit.Contrib.SA_Score import sascorer


def canonical(smiles: str) -> str:
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        return ""
    return Chem.MolToSmiles(molecule, canonical=True, isomericSmiles=True)


def numeric(value: str) -> float | None:
    value = value.strip().replace("<", "")
    try:
        return float(value)
    except ValueError:
        return None


def minmax(values: list[float], value: float | None) -> float:
    if value is None:
        return 0.0
    low, high = min(values), max(values)
    return 1.0 if low == high else (value - low) / (high - low)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--literature", type=Path, required=True)
    parser.add_argument("--gnina", type=Path, required=True)
    parser.add_argument("--routes", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    literature = list(csv.DictReader(args.literature.open(encoding="utf-8")))
    gnina = {canonical(row["smiles"]): row for row in csv.DictReader(args.gnina.open(encoding="utf-8"))
             if not row.get("error") and row.get("cnn_affinity")}
    route_data = json.loads(args.routes.read_text(encoding="utf-8"))["data"]
    routes = {canonical(row["target"]): row for row in route_data}
    affinities = [float(row["cnn_affinity"]) for row in gnina.values()]
    pic50s = [-math.log10(value * 1e-6) for row in literature
              if (value := numeric(row["TYK2 JH2 binding (IC50 uM)"])) is not None and value > 0]

    rows = []
    for source in literature:
        smiles = canonical(source["SMILES"])
        molecule = Chem.MolFromSmiles(smiles)
        if molecule is None or smiles not in gnina:
            continue
        measured_ic50 = numeric(source["TYK2 JH2 binding (IC50 uM)"])
        pic50 = -math.log10(measured_ic50 * 1e-6) if measured_ic50 and measured_ic50 > 0 else None
        gnina_affinity = float(gnina[smiles]["cnn_affinity"])
        route = routes.get(smiles, {})
        sa_raw = float(sascorer.calculateScore(molecule))
        # Low SA scores are better; this smooth proxy prevents SA from acting
        # as a stronger constraint than its inferred 7% final contribution.
        sa_proxy = max(0.0, min(1.0, (10.0 - sa_raw) / 9.0))
        binding_proxy = (0.65 * minmax(pic50s, pic50) + 0.35 * minmax(affinities, gnina_affinity)
                         if pic50 is not None else minmax(affinities, gnina_affinity))
        solved = bool(route.get("is_solved"))
        steps = int(route.get("number_of_steps", 99))
        stock_fraction = (float(route.get("number_of_precursors_in_stock", 0)) /
                          max(1.0, float(route.get("number_of_precursors", 0))))
        # These compounds have published experimental preparations.  A failed
        # AiZynth search therefore reduces confidence but is not a rules-based
        # rejection.  The patent route still needs conversion to reaction SMILES.
        route_proxy = (0.75 + 0.25 / max(1, steps)) if solved else 0.45 + 0.20 * stock_fraction
        overall = 0.56 * binding_proxy + 0.07 + 0.07 * sa_proxy + 0.30 * route_proxy
        rows.append({
            "compound": source["Compound"], "smiles": smiles, "experimental_ic50_uM": measured_ic50 or "",
            "experimental_pic50": "" if pic50 is None else pic50, "cnn_affinity": gnina_affinity,
            "cnn_score": float(gnina[smiles]["cnn_score"]), "vina_affinity": float(gnina[smiles]["vina_affinity"]),
            "mw": Descriptors.MolWt(molecule), "qed": QED.qed(molecule), "sa_raw": sa_raw,
            "aizynth_solved": solved, "route_steps": "" if not route else steps,
            "stock_fraction": stock_fraction, "binding_proxy": binding_proxy,
            "route_proxy": route_proxy, "prelim_score_proxy": overall,
        })
    rows.sort(key=lambda row: float(row["prelim_score_proxy"]), reverse=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader(); writer.writerows(rows)
    print(json.dumps({"ranked": len(rows), "best": rows[0] if rows else None}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
