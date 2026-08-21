#!/usr/bin/env python3
"""Apply the frozen chemistry and Vina protocol to 3D generator outputs."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import FilterCatalog
from vina import Vina

from run_docking_baseline import filter_molecule, ligand_pdbqt


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sdf-dir", type=Path, required=True)
    parser.add_argument("--receptor", type=Path, required=True)
    parser.add_argument("--center", type=float, nargs=3, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--box-size", type=float, default=22.0)
    parser.add_argument("--exhaustiveness", type=int, default=8)
    parser.add_argument("--cpu", type=int, default=4)
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    params = FilterCatalog.FilterCatalogParams()
    params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains = FilterCatalog.FilterCatalog(params)
    vina = Vina(sf_name="vina", seed=20260815, cpu=args.cpu, verbosity=0)
    vina.set_receptor(str(args.receptor))
    vina.compute_vina_maps(center=args.center, box_size=[args.box_size] * 3)
    rows = []
    for index, path in enumerate(sorted(args.sdf_dir.glob("*.sdf"))):
        molecule = Chem.SDMolSupplier(str(path), removeHs=False)[0]
        if molecule is None:
            rows.append({"source": path.name, "smiles": "", "accepted": False, "error": "RDKit failed to parse"})
            continue
        smiles = Chem.MolToSmiles(Chem.RemoveHs(molecule), canonical=True)
        accepted, properties = filter_molecule(Chem.RemoveHs(molecule), pains)
        row = {"source": path.name, "smiles": smiles, "accepted": accepted,
               "vina_affinity": None, "error": "", **properties}
        if accepted:
            try:
                vina.set_ligand_from_string(ligand_pdbqt(Chem.RemoveHs(molecule), 20260815 + index))
                vina.dock(exhaustiveness=args.exhaustiveness, n_poses=3)
                row["vina_affinity"] = float(vina.energies(n_poses=1)[0][0])
            except Exception as error:
                row["accepted"] = False
                row["error"] = f"{type(error).__name__}: {error}"
        rows.append(row)
    rows.sort(key=lambda r: float("inf") if r.get("vina_affinity") is None else r["vina_affinity"])
    fields = ["source", "smiles", "accepted", "vina_affinity", "mw", "clogp", "hbd", "hba", "rotors", "qed", "sa", "pains", "error"]
    with args.output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader(); writer.writerows(rows)
    print(json.dumps({"generated": len(rows), "docked": sum(r.get("vina_affinity") is not None for r in rows),
                      "best": next((r for r in rows if r.get("vina_affinity") is not None), None)}))


if __name__ == "__main__":
    main()
