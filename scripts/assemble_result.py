#!/usr/bin/env python3
"""Select route-complete leads from measured docking results and write result.csv."""
from __future__ import annotations

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path

from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem


def canonical_smiles(smiles: str) -> str:
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        raise ValueError(f"invalid route SMILES: {smiles}")
    for atom in molecule.GetAtoms():
        atom.SetAtomMapNum(0)
    return Chem.MolToSmiles(molecule, canonical=True)


def route_text(record: dict) -> str:
    """Convert AiZynthFinder's retrosynthetic tree into forward reaction text."""
    # Some AiZynthFinder JSON exports place solved state only on the enclosing
    # record, while retaining the route tree without an ``is_solved`` field.
    tree = next((x for x in record.get("trees", []) if x.get("is_solved")), None)
    if tree is None and record.get("is_solved") and record.get("trees"):
        tree = record["trees"][0]
    if tree is None:
        raise ValueError("no solved route tree")
    reactions: list[str] = []

    def walk(molecule: dict) -> None:
        if molecule.get("in_stock"):
            return
        children = molecule.get("children", [])
        if not children:
            raise ValueError("unsolved branch")
        reaction = children[0]
        for precursor in reaction.get("children", []):
            walk(precursor)
        retro = reaction["metadata"]["mapped_reaction_smiles"]
        product, precursors = retro.split(">>")
        reactions.append(f"{canonical_smiles(precursors)}>>{canonical_smiles(product)}")

    walk(tree)
    if not reactions:
        raise ValueError("empty route")
    return ",".join(reactions)


def tanimoto(left: str, right: str) -> float:
    a = AllChem.GetMorganFingerprintAsBitVect(Chem.MolFromSmiles(left), 2, nBits=2048)
    b = AllChem.GetMorganFingerprintAsBitVect(Chem.MolFromSmiles(right), 2, nBits=2048)
    return float(DataStructs.TanimotoSimilarity(a, b))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidates", type=Path, action="append", required=True)
    parser.add_argument("--gnina", type=Path, action="append", required=True)
    parser.add_argument("--routes", type=Path, action="append", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--max-leads", type=int, default=10)
    args = parser.parse_args()

    base: dict[str, dict] = {}
    for path in args.candidates:
        for row in csv.DictReader(path.open(encoding="utf-8")):
            if row.get("accepted") == "True" and row.get("vina_affinity") not in (None, ""):
                base[row["smiles"]] = row
    measured: dict[str, list[tuple[float, float]]] = defaultdict(list)
    for directory in args.gnina:
        for path in sorted(directory.rglob("gnina_scores.csv")):
            for row in csv.DictReader(path.open(encoding="utf-8")):
                if row.get("error") or not row.get("cnn_affinity") or not row.get("cnn_score"):
                    continue
                measured[row["smiles"]].append((float(row["cnn_affinity"]), float(row["cnn_score"])))
    routes: dict[str, str] = {}
    for path in args.routes:
        for record in json.loads(path.read_text(encoding="utf-8"))["data"]:
            if record.get("is_solved"):
                routes[canonical_smiles(record["target"])] = route_text(record)
    rows = []
    for smiles, values in measured.items():
        if smiles not in base or smiles not in routes:
            continue
        affinity = sum(x[0] for x in values) / len(values)
        score = sum(x[1] for x in values) / len(values)
        row = dict(base[smiles])
        row.update({"mol_smiles": smiles, "route": routes[smiles], "cnn_affinity": affinity,
                    "cnn_score": score, "measurements": len(values)})
        rows.append(row)
    if not rows:
        raise RuntimeError("no route-complete GNINA-measured candidates")
    for field in ("cnn_affinity", "cnn_score"):
        lo, hi = min(float(r[field]) for r in rows), max(float(r[field]) for r in rows)
        for row in rows:
            row[f"{field}_norm"] = 1.0 if hi == lo else (float(row[field]) - lo) / (hi - lo)
    for row in rows:
        row["rank_score"] = 0.65 * row["cnn_affinity_norm"] + 0.35 * row["cnn_score_norm"]
    rows.sort(key=lambda r: r["rank_score"], reverse=True)
    selected: list[dict] = []
    for row in rows:
        if all(tanimoto(row["mol_smiles"], prior["mol_smiles"]) < 0.78 for prior in selected):
            selected.append(row)
        if len(selected) == args.max_leads:
            break
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=("mol_smiles", "route"), extrasaction="ignore")
        writer.writeheader(); writer.writerows(selected)
    print(json.dumps({"route_complete_measured": len(rows), "selected": len(selected),
                      "best": selected[0]["mol_smiles"]}, ensure_ascii=False))


if __name__ == "__main__":
    main()
