#!/usr/bin/env python3
"""Audit route leaves against an AiZynth stock without assuming it is official."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

from aizynthfinder.aizynthfinder import AiZynthFinder
from aizynthfinder.chem import Molecule
from rdkit import Chem


def canonical(smiles: str) -> str:
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        raise ValueError(smiles)
    return Chem.MolToSmiles(molecule, canonical=True, isomericSmiles=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--result", type=Path, required=True)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    finder = AiZynthFinder(configfile=str(args.config))
    finder.stock.select(finder.stock.items)
    output = []
    for row in csv.DictReader(args.result.open(encoding="utf-8")):
        reactions = [step.split(">>") for step in row["route"].split(",")]
        products = {canonical(product) for _, product in reactions}
        leaves = sorted(
            {
                canonical(reactant)
                for reactants, _ in reactions
                for reactant in reactants.split(".")
                if canonical(reactant) not in products
            }
        )
        stock_flags = [Molecule(smiles=smiles) in finder.stock for smiles in leaves]
        output.append(
            {
                "mol_smiles": canonical(row["mol_smiles"]),
                "route_reactions": len(reactions),
                "starting_materials": len(leaves),
                "zinc_stock_count": sum(stock_flags),
                "zinc_stock_fraction": sum(stock_flags) / len(leaves),
                "not_in_zinc": ";".join(smiles for smiles, present in zip(leaves, stock_flags) if not present),
            }
        )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=output[0].keys())
        writer.writeheader()
        writer.writerows(output)
    mean = sum(row["zinc_stock_fraction"] for row in output) / len(output)
    print(f"audited {len(output)} routes; mean ZINC leaf fraction={mean:.3f}")


if __name__ == "__main__":
    main()
