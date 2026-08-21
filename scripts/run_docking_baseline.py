#!/usr/bin/env python3
"""Generate and dock an auditable, non-submission amide-library baseline.

This is an AutoGrow/GENERA-style *first control*, not a final answer bank:
every run combines simple purchasable-like acid and amine fragments afresh,
filters chemistry before docking, and records every rejected candidate.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from meeko import MoleculePreparation, PDBQTWriterLegacy
from rdkit import Chem
from rdkit.Chem import AllChem, Crippen, Descriptors, FilterCatalog, Lipinski, QED
from rdkit.Contrib.SA_Score import sascorer
from vina import Vina


ACIDS = [
    "O=C(O)c1ccccc1", "O=C(O)c1ncccc1", "O=C(O)c1cc(F)ccc1",
    "O=C(O)c1ccc(Cl)cc1", "O=C(O)c1ccc2[nH]cc(C(=O)O)c2c1",
    "O=C(O)c1cc(OC)ccc1", "O=C(O)c1cncc(F)c1", "O=C(O)c1ccc(C#N)cc1",
]
AMINES = [
    "N1CCCCC1", "N1CCOCC1", "N1CCNCC1", "NCc1ccccc1", "Nc1nccs1",
    "NCC1CC1", "NCCO", "NCC(F)(F)F", "N1CCC(CO)CC1", "Nc1ccncc1",
]


def make_candidates() -> list[tuple[str, Chem.Mol]]:
    reaction = AllChem.ReactionFromSmarts("[C:1](=[O:2])[O;H1:3].[N;!$(N[C,S]=O):4]>>[C:1](=[O:2])[N:4]")
    products: dict[str, Chem.Mol] = {}
    for acid in ACIDS:
        for amine in AMINES:
            for outcome in reaction.RunReactants((Chem.MolFromSmiles(acid), Chem.MolFromSmiles(amine))):
                molecule = outcome[0]
                try:
                    Chem.SanitizeMol(molecule)
                except Chem.MolSanitizeException:
                    continue
                smiles = Chem.MolToSmiles(molecule, canonical=True)
                products[smiles] = molecule
    return sorted(products.items())


def filter_molecule(molecule: Chem.Mol, pains: FilterCatalog.FilterCatalog) -> tuple[bool, dict[str, float | int | bool]]:
    values = {
        "mw": Descriptors.MolWt(molecule), "clogp": Crippen.MolLogP(molecule),
        "hbd": Lipinski.NumHDonors(molecule), "hba": Lipinski.NumHAcceptors(molecule),
        "rotors": Lipinski.NumRotatableBonds(molecule), "qed": QED.qed(molecule),
        "sa": sascorer.calculateScore(molecule), "pains": pains.HasMatch(molecule),
    }
    accepted = (150 <= values["mw"] <= 500 and values["clogp"] <= 5 and values["hbd"] <= 5
                and values["hba"] <= 10 and values["rotors"] <= 10 and values["sa"] <= 5.5
                and not values["pains"])
    return accepted, values


def ligand_pdbqt(molecule: Chem.Mol, seed: int) -> str:
    molecule = Chem.AddHs(Chem.Mol(molecule))
    if AllChem.EmbedMolecule(molecule, randomSeed=seed, useRandomCoords=True) != 0:
        raise ValueError("3D embedding failed")
    AllChem.MMFFOptimizeMolecule(molecule, maxIters=300)
    setup = MoleculePreparation().prepare(molecule)[0]
    pdbqt, ok, error = PDBQTWriterLegacy.write_string(setup)
    if not ok:
        raise ValueError(error)
    return pdbqt


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--receptor", type=Path, required=True)
    parser.add_argument("--center", type=float, nargs=3, required=True)
    parser.add_argument("--box-size", type=float, default=22.)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=20260814)
    parser.add_argument("--exhaustiveness", type=int, default=8)
    parser.add_argument("--cpu", type=int, default=4)
    parser.add_argument("--limit", type=int, default=0,
                        help="optional deterministic prefix size for smoke and staged experiments")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    catalog_params = FilterCatalog.FilterCatalogParams()
    catalog_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains = FilterCatalog.FilterCatalog(catalog_params)
    vina = Vina(sf_name="vina", seed=args.seed, cpu=args.cpu, verbosity=0)
    vina.set_receptor(str(args.receptor))
    vina.compute_vina_maps(center=args.center, box_size=[args.box_size] * 3)

    rows = []
    candidates = make_candidates()
    if args.limit:
        candidates = candidates[:args.limit]
    for index, (smiles, molecule) in enumerate(candidates):
        keep, info = filter_molecule(molecule, pains)
        result = {"smiles": smiles, "index": index, **info, "accepted": keep, "vina_affinity": None, "error": ""}
        if keep:
            try:
                vina.set_ligand_from_string(ligand_pdbqt(molecule, args.seed + index))
                vina.dock(exhaustiveness=args.exhaustiveness, n_poses=3)
                result["vina_affinity"] = float(vina.energies(n_poses=1)[0][0])
            except Exception as error:  # each invalid candidate is retained for audit
                result["accepted"] = False
                result["error"] = f"{type(error).__name__}: {error}"
        rows.append(result)
        print(json.dumps({"stage": "dock", "candidate": index + 1, "total": len(candidates),
                          "accepted": result["accepted"], "affinity": result["vina_affinity"]}), flush=True)
    rows.sort(key=lambda row: float("inf") if row["vina_affinity"] is None else row["vina_affinity"])
    fields = ["smiles", "index", "accepted", "vina_affinity", "mw", "clogp", "hbd", "hba", "rotors", "qed", "sa", "pains", "error"]
    with (args.output / "screened_candidates.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader(); writer.writerows(rows)
    summary = {"generator": "reaction-enumerated amide baseline", "total": len(rows),
               "docked": sum(row["vina_affinity"] is not None for row in rows),
               "top10": [row for row in rows if row["vina_affinity"] is not None][:10]}
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps({key: value for key, value in summary.items() if key != "top10"}))


if __name__ == "__main__":
    main()
