#!/usr/bin/env python3
"""Enumerate and dock non-amide reaction families with provenance for every lead."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from meeko import MoleculePreparation, PDBQTWriterLegacy
from rdkit import Chem
from rdkit.Chem import AllChem, FilterCatalog
from vina import Vina

from run_docking_baseline import AMINES, filter_molecule, ligand_pdbqt

SULFONYL_CHLORIDES = [
    "O=S(=O)(Cl)c1ccccc1", "Cc1ccc(S(=O)(=O)Cl)cc1", "COc1ccc(S(=O)(=O)Cl)cc1",
    "N#Cc1ccc(S(=O)(=O)Cl)cc1", "O=S(=O)(Cl)c1cc(F)ccc1", "O=S(=O)(Cl)c1ncccc1",
]
ISOCYANATES = [
    "O=C=Nc1ccccc1", "O=C=Nc1ccc(F)cc1", "O=C=Nc1ccc(C#N)cc1",
    "O=C=Nc1ncccc1", "CC(C)(C)N=C=O", "O=C=NCC(F)(F)F",
]

REACTIONS = {
    "sulfonamide": AllChem.ReactionFromSmarts("[S:1](=[O:2])(=[O:3])[Cl:4].[N;!$(N[C,S]=O):5]>>[S:1](=[O:2])(=[O:3])[N:5]"),
    "urea": AllChem.ReactionFromSmarts("[N:1]=[C:2]=[O:3].[N;!$(N[C,S]=O):4]>>[N:1][C:2](=[O:3])[N:4]"),
}


def candidates() -> list[dict[str, object]]:
    products: dict[str, dict[str, object]] = {}
    for family, electrophiles in (("sulfonamide", SULFONYL_CHLORIDES), ("urea", ISOCYANATES)):
        reaction = REACTIONS[family]
        for electrophile in electrophiles:
            for amine in AMINES:
                for outcome in reaction.RunReactants((Chem.MolFromSmiles(electrophile), Chem.MolFromSmiles(amine))):
                    mol = outcome[0]
                    try:
                        Chem.SanitizeMol(mol)
                    except Chem.MolSanitizeException:
                        continue
                    smiles = Chem.MolToSmiles(mol, canonical=True)
                    products.setdefault(smiles, {"smiles": smiles, "family": family,
                                                  "electrophile": electrophile, "amine": amine,
                                                  "mol": mol})
    return [products[key] for key in sorted(products)]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--receptor", type=Path, required=True)
    parser.add_argument("--center", type=float, nargs=3, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--box-size", type=float, default=22.0)
    parser.add_argument("--seed", type=int, default=20260816)
    parser.add_argument("--exhaustiveness", type=int, default=8)
    parser.add_argument("--cpu", type=int, default=8)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    params = FilterCatalog.FilterCatalogParams()
    params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains = FilterCatalog.FilterCatalog(params)
    vina = Vina(sf_name="vina", seed=args.seed, cpu=args.cpu, verbosity=0)
    vina.set_receptor(str(args.receptor))
    vina.compute_vina_maps(center=args.center, box_size=[args.box_size] * 3)
    rows = []
    for index, item in enumerate(candidates()):
        mol = item.pop("mol")
        accepted, props = filter_molecule(mol, pains)
        row = {"index": index, **item, **props, "accepted": accepted, "vina_affinity": "", "error": ""}
        if accepted:
            try:
                vina.set_ligand_from_string(ligand_pdbqt(mol, args.seed + index))
                vina.dock(exhaustiveness=args.exhaustiveness, n_poses=3)
                row["vina_affinity"] = vina.energies(n_poses=1)[0][0]
            except Exception as error:
                row["accepted"] = False
                row["error"] = f"{type(error).__name__}: {error}"
        rows.append(row)
        print(json.dumps({"candidate": index + 1, "total": len(candidates()), "family": row["family"],
                          "affinity": row["vina_affinity"]}), flush=True)
    rows.sort(key=lambda row: float("inf") if row["vina_affinity"] == "" else row["vina_affinity"])
    fields = ["index", "smiles", "family", "electrophile", "amine", "accepted", "vina_affinity", "mw", "clogp", "hbd", "hba", "rotors", "qed", "sa", "pains", "error"]
    with (args.output / "screened_candidates.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader(); writer.writerows(rows)
    (args.output / "summary.json").write_text(json.dumps({"total": len(rows), "families": ["sulfonamide", "urea"]}, indent=2))


if __name__ == "__main__":
    main()
