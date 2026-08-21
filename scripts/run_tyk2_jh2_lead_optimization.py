#!/usr/bin/env python3
"""Reaction-inspired TYK2-JH2 lead optimisation around public 8TB6 ligand ZOI.

This is deliberately a small, explainable medicinal-chemistry neighbourhood:
the JH2 hinge-binding pyrrolopyridine-urea motif is retained while solvent
exposed urea and pyridyl/THF substituents are varied.  Molecules are created
afresh, property-filtered and docked against the calibrated blind target.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from meeko import MoleculePreparation, PDBQTWriterLegacy
from rdkit import Chem
from rdkit.Chem import AllChem, Crippen, Descriptors, Lipinski, QED
from rdkit.Contrib.SA_Score import sascorer
from vina import Vina


# Each field corresponds to a late-stage, chemically interpretable variation
# (O-dealkylation/alkylation, heteroaryl substitution, or urea diversification).
SCAFFOLDS = [
    "{alkoxy}[C@@]1(c2cccc(-c3cn({nsub})c4cnc({urea})cc34)n2)CCOC1",
    "{alkoxy}[C@@]1(c2ccc(F)c(-c3cn({nsub})c4cnc({urea})cc34)n2)CCOC1",
    "{alkoxy}[C@@]1(c2cc(F)cc(-c3cn({nsub})c4cnc({urea})cc34)n2)CCOC1",
]
ALKOXIES = ["CO", "CCO", "O"]
N_SUBSTITUENTS = ["C", "CC"]
UREAS = ["NC(N)=O", "NC(=O)NC", "NC(=O)NCCO", "NC(=O)NCC(F)F"]


def ligand_pdbqt(mol: Chem.Mol, seed: int) -> str:
    mol = Chem.AddHs(Chem.Mol(mol))
    if AllChem.EmbedMolecule(mol, randomSeed=seed, useRandomCoords=True) != 0:
        raise ValueError("3D embedding failed")
    AllChem.MMFFOptimizeMolecule(mol, maxIters=400)
    setup = MoleculePreparation().prepare(mol)[0]
    pdbqt, ok, error = PDBQTWriterLegacy.write_string(setup)
    if not ok:
        raise ValueError(error)
    return pdbqt


def generate() -> list[tuple[str, dict[str, str], Chem.Mol]]:
    products: dict[str, tuple[dict[str, str], Chem.Mol]] = {}
    for scaffold_id, scaffold in enumerate(SCAFFOLDS):
        for alkoxy in ALKOXIES:
            for nsub in N_SUBSTITUENTS:
                for urea in UREAS:
                    meta = {"scaffold": str(scaffold_id), "alkoxy": alkoxy, "n_sub": nsub, "urea": urea}
                    mol = Chem.MolFromSmiles(scaffold.format(alkoxy=alkoxy, nsub=nsub, urea=urea))
                    if mol is None:
                        continue
                    smiles = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
                    products[smiles] = (meta, mol)
    return [(smiles, meta, mol) for smiles, (meta, mol) in sorted(products.items())]


def acceptable(mol: Chem.Mol) -> dict[str, float | int | bool]:
    values = {"mw": Descriptors.MolWt(mol), "clogp": Crippen.MolLogP(mol),
              "hbd": Lipinski.NumHDonors(mol), "hba": Lipinski.NumHAcceptors(mol),
              "rotors": Lipinski.NumRotatableBonds(mol), "qed": QED.qed(mol),
              "sa": sascorer.calculateScore(mol)}
    values["accepted"] = bool(values["mw"] <= 550 and values["clogp"] <= 5.0 and values["hbd"] <= 5
                              and values["hba"] <= 10 and values["rotors"] <= 10 and values["sa"] <= 5.5)
    return values


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--receptor", type=Path, required=True)
    parser.add_argument("--center", type=float, nargs=3, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--box-size", type=float, default=20.0)
    parser.add_argument("--seed", type=int, default=20260819)
    parser.add_argument("--exhaustiveness", type=int, default=8)
    parser.add_argument("--cpu", type=int, default=8)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    vina = Vina(sf_name="vina", seed=args.seed, cpu=args.cpu, verbosity=0)
    vina.set_receptor(str(args.receptor))
    vina.compute_vina_maps(center=args.center, box_size=[args.box_size] * 3)
    rows = []
    candidates = generate()
    for index, (smiles, meta, mol) in enumerate(candidates):
        values = acceptable(mol)
        row = {"index": index, "smiles": smiles, **meta, **values, "vina_affinity": "", "error": ""}
        if row["accepted"]:
            try:
                vina.set_ligand_from_string(ligand_pdbqt(mol, args.seed + index))
                vina.dock(exhaustiveness=args.exhaustiveness, n_poses=3)
                row["vina_affinity"] = float(vina.energies(n_poses=1)[0][0])
            except Exception as error:
                row["accepted"] = False
                row["error"] = f"{type(error).__name__}: {error}"
        rows.append(row)
        print(json.dumps({"stage": "dock", "candidate": index + 1, "total": len(candidates),
                          "accepted": row["accepted"], "affinity": row["vina_affinity"]}), flush=True)
    rows.sort(key=lambda row: float("inf") if row["vina_affinity"] == "" else row["vina_affinity"])
    fields = list(rows[0])
    with (args.output / "screened_candidates.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader(); writer.writerows(rows)
    summary = {"generator": "TYK2-JH2 ZOI lead optimisation", "total": len(rows),
               "docked": sum(row["vina_affinity"] != "" for row in rows), "top10": rows[:10]}
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({key: value for key, value in summary.items() if key != "top10"}))


if __name__ == "__main__":
    main()
