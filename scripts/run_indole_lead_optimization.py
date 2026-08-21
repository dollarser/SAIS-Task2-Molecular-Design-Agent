#!/usr/bin/env python3
"""Generate and dock a target-specific analogue series around the best scaffold.

This is a reaction-based design step, not a lookup table: amine building
blocks are coupled afresh to two related indole diacids, then every product is
filtered and evaluated in the pocket selected from the input protein.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem, FilterCatalog
from vina import Vina

from run_docking_baseline import filter_molecule, ligand_pdbqt


# Both acids preserve the carboxylate/indole hydrogen-bonding motif observed
# in the strongest prior docking poses.  The amines deliberately span neutral,
# polar, benzylic and heteroaryl vectors without relying on scored molecules.
INDOLE_DIACIDS = [
    "O=C(O)c1ccc2[nH]cc(C(=O)O)c2c1",
    "O=C(O)c1cc2cc(C(=O)O)[nH]c2cc1F",
]
AMINES = [
    "NCc1ccccc1", "NCc1ccc(F)cc1", "NCc1ccc(Cl)cc1", "NCc1ccc(OC)cc1",
    "NCc1ccncc1", "NCc1ncccc1", "NCC1CC1", "NCCO", "NCC(F)(F)F",
    "N1CCCCC1", "N1CCOCC1", "N1CCNCC1", "N1CCC(CO)CC1", "N1CCOC(CO)C1",
    "Nc1ccncc1", "Nc1nccs1", "Nc1ncc(F)cc1", "NCCc1ccccc1",
]


def make_candidates() -> list[dict[str, object]]:
    reaction = AllChem.ReactionFromSmarts(
        "[C:1](=[O:2])[O;H1:3].[N;!$(N[C,S]=O):4]>>[C:1](=[O:2])[N:4]"
    )
    products: dict[str, dict[str, object]] = {}
    for acid in INDOLE_DIACIDS:
        for amine in AMINES:
            for product in reaction.RunReactants((Chem.MolFromSmiles(acid), Chem.MolFromSmiles(amine))):
                mol = product[0]
                try:
                    Chem.SanitizeMol(mol)
                except Chem.MolSanitizeException:
                    continue
                smiles = Chem.MolToSmiles(mol, canonical=True)
                products[smiles] = {"smiles": smiles, "acid": acid, "amine": amine, "mol": mol}
    return [products[key] for key in sorted(products)]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--receptor", type=Path, required=True)
    parser.add_argument("--center", type=float, nargs=3, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--box-size", type=float, default=22.0)
    parser.add_argument("--exhaustiveness", type=int, default=12)
    parser.add_argument("--cpu", type=int, default=8)
    parser.add_argument("--seed", type=int, default=20260819)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    catalog = FilterCatalog.FilterCatalogParams()
    catalog.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains = FilterCatalog.FilterCatalog(catalog)
    vina = Vina(sf_name="vina", seed=args.seed, cpu=args.cpu, verbosity=0)
    vina.set_receptor(str(args.receptor))
    vina.compute_vina_maps(center=args.center, box_size=[args.box_size] * 3)
    rows = []
    candidates = make_candidates()
    for index, item in enumerate(candidates):
        mol = item.pop("mol")
        accepted, props = filter_molecule(mol, pains)
        row = {"index": index, **item, **props, "accepted": accepted, "vina_affinity": "", "error": ""}
        if accepted:
            try:
                vina.set_ligand_from_string(ligand_pdbqt(mol, args.seed + index))
                vina.dock(exhaustiveness=args.exhaustiveness, n_poses=5)
                row["vina_affinity"] = float(vina.energies(n_poses=1)[0][0])
            except Exception as error:
                row["accepted"] = False
                row["error"] = f"{type(error).__name__}: {error}"
        rows.append(row)
        print(json.dumps({"stage": "lead_optimization", "candidate": index + 1,
                          "total": len(candidates), "affinity": row["vina_affinity"]}), flush=True)
    rows.sort(key=lambda row: float("inf") if row["vina_affinity"] == "" else row["vina_affinity"])
    fields = ["index", "smiles", "acid", "amine", "accepted", "vina_affinity", "mw", "clogp", "hbd", "hba", "rotors", "qed", "sa", "pains", "error"]
    with (args.output / "screened_candidates.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader(); writer.writerows(rows)
    summary = {"generator": "indole-diacid reaction lead optimization", "total": len(rows),
               "docked": sum(row["vina_affinity"] != "" for row in rows),
               "top12": [row for row in rows if row["vina_affinity"] != ""][:12]}
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
