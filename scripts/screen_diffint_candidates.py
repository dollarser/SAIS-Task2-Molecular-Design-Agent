#!/usr/bin/env python3
"""Deduplicate and medicinal-chemistry screen multi-record DiffInt SDF files."""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

from rdkit import Chem
from rdkit import RDConfig
from rdkit.Chem import Crippen, Descriptors, FilterCatalog, Lipinski, QED

try:
    from rdkit.Contrib.SA_Score import sascorer
except ModuleNotFoundError:
    # Older conda RDKit builds install Contrib beside the Python package.
    sys.path.append(str(Path(RDConfig.RDContribDir) / "SA_Score"))
    import sascorer


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sdf", type=Path, action="append", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--accepted-smi", type=Path, required=True)
    args = parser.parse_args()

    params = FilterCatalog.FilterCatalogParams()
    params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains = FilterCatalog.FilterCatalog(params)
    seen: set[str] = set()
    rows = []
    for path in args.sdf:
        for record_index, molecule in enumerate(Chem.SDMolSupplier(str(path), removeHs=False)):
            row = {"source": str(path), "record_index": record_index, "status": "invalid"}
            if molecule is None:
                rows.append(row)
                continue
            molecule = Chem.RemoveHs(molecule)
            smiles = Chem.MolToSmiles(molecule, canonical=True, isomericSmiles=True)
            if smiles in seen:
                row.update({"smiles": smiles, "status": "duplicate"})
                rows.append(row)
                continue
            seen.add(smiles)
            values = {
                "smiles": smiles,
                "mw": Descriptors.MolWt(molecule),
                "clogp": Crippen.MolLogP(molecule),
                "hbd": Lipinski.NumHDonors(molecule),
                "hba": Lipinski.NumHAcceptors(molecule),
                "rotors": Lipinski.NumRotatableBonds(molecule),
                "qed": QED.qed(molecule),
                "sa": sascorer.calculateScore(molecule),
                "pains": pains.HasMatch(molecule),
            }
            accepted = (
                "." not in smiles
                and
                180 <= values["mw"] <= 550
                and -1 <= values["clogp"] <= 6
                and values["hbd"] <= 5
                and values["hba"] <= 10
                and values["rotors"] <= 10
                and values["qed"] >= 0.35
                and values["sa"] <= 5.0
                and not values["pains"]
            )
            row.update(values)
            row["status"] = "accepted" if accepted else "rejected"
            rows.append(row)

    fields = [
        "source", "record_index", "smiles", "status", "mw", "clogp", "hbd",
        "hba", "rotors", "qed", "sa", "pains",
    ]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    accepted_rows = [row for row in rows if row["status"] == "accepted"]
    accepted_rows.sort(key=lambda row: (-float(row["qed"]), float(row["sa"])))
    args.accepted_smi.write_text(
        "".join(f'{row["smiles"]} diffint_{index:03d}\n' for index, row in enumerate(accepted_rows)),
        encoding="utf-8",
    )
    counts = {status: sum(row["status"] == status for row in rows) for status in ["accepted", "rejected", "duplicate", "invalid"]}
    print(f"records={len(rows)} unique={len(seen)} counts={counts}")


if __name__ == "__main__":
    main()
