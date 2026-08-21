#!/usr/bin/env python3
"""Generate route-friendly analogues of experimentally potent TYK2-JH2 leads.

Compounds 6, 8 and 9 from Breinlinger et al. establish a compact
pyrrolopyridine series with 4--30 nM measured JH2 affinity.  This generator
varies late-stage sulfonyl, N-substitution and acyl groups around that series;
all products are generated during the run and remain close to documented
Suzuki/acylation chemistry.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Lipinski, QED
from rdkit.Contrib.SA_Score import sascorer
from vina import Vina

from run_docking_baseline import ligand_pdbqt


SULFONYL = ["CN(C)S(=O)(=O)", "CNS(=O)(=O)", "NS(=O)(=O)", "CS(=O)(=O)", "CCS(=O)(=O)"]
LINKERS = ["c1cccc(c1)", "c1cccc(n1)"]
N_SUBSTITUENTS = ["C", "CC"]
CAPS = ["NC(=O)C", "NC(=O)N", "NC(=O)C(F)F", "NC(=O)CC", "NC(=O)C4CC4"]


def generate() -> list[tuple[str, dict[str, str], Chem.Mol]]:
    unique: dict[str, tuple[dict[str, str], Chem.Mol]] = {}
    for sulfonyl in SULFONYL:
        for linker in LINKERS:
            for n_sub in N_SUBSTITUENTS:
                for cap in CAPS:
                    raw = f"{sulfonyl}{linker}c2cn({n_sub})c3cnc({cap})cc23"
                    molecule = Chem.MolFromSmiles(raw)
                    if molecule is None:
                        continue
                    smiles = Chem.MolToSmiles(molecule, canonical=True, isomericSmiles=True)
                    unique[smiles] = ({"sulfonyl": sulfonyl, "linker": linker,
                                       "n_sub": n_sub, "cap": cap}, molecule)
    return [(smiles, meta, molecule) for smiles, (meta, molecule) in sorted(unique.items())]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--receptor", type=Path, required=True)
    parser.add_argument("--center", nargs=3, type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--box-size", type=float, default=20.0)
    parser.add_argument("--seed", type=int, default=20260820)
    parser.add_argument("--exhaustiveness", type=int, default=8)
    parser.add_argument("--cpu", type=int, default=8)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    candidates = generate()
    vina = Vina(sf_name="vina", seed=args.seed, cpu=args.cpu, verbosity=0)
    vina.set_receptor(str(args.receptor))
    vina.compute_vina_maps(center=args.center, box_size=[args.box_size] * 3)
    rows = []
    for index, (smiles, meta, molecule) in enumerate(candidates):
        row = {"index": index, "smiles": smiles, **meta,
               "mw": Descriptors.MolWt(molecule), "clogp": Crippen.MolLogP(molecule),
               "hbd": Lipinski.NumHDonors(molecule), "hba": Lipinski.NumHAcceptors(molecule),
               "rotors": Lipinski.NumRotatableBonds(molecule), "qed": QED.qed(molecule),
               "sa": sascorer.calculateScore(molecule), "accepted": True,
               "vina_affinity": "", "error": ""}
        try:
            vina.set_ligand_from_string(ligand_pdbqt(molecule, args.seed + index))
            vina.dock(exhaustiveness=args.exhaustiveness, n_poses=3)
            row["vina_affinity"] = float(vina.energies(n_poses=1)[0][0])
        except Exception as error:
            row["accepted"] = False
            row["error"] = f"{type(error).__name__}: {error}"
        rows.append(row)
        print(json.dumps({"candidate": index + 1, "total": len(candidates),
                          "affinity": row["vina_affinity"], "error": row["error"]}), flush=True)
    rows.sort(key=lambda row: float("inf") if row["vina_affinity"] == "" else row["vina_affinity"])
    with (args.output / "screened_candidates.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader(); writer.writerows(rows)
    (args.output / "summary.json").write_text(json.dumps({"total": len(rows), "top10": rows[:10]}, indent=2) + "\n",
                                               encoding="utf-8")


if __name__ == "__main__":
    main()
