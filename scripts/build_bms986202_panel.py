#!/usr/bin/env python3
"""Build a traceable TYK2 JH2 panel from the BMS-986202 primary-paper CSV."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, FilterCatalog, Lipinski, QED
from rdkit.Contrib.SA_Score import sascorer


def potency(value: str) -> float:
    """Return the numeric bound; '<0.25' is intentionally ranked as 0.25."""
    return float(value.strip().lstrip("<>").strip())


def canonical(smiles: str, remove_deuterium: bool = False) -> str:
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        raise ValueError(f"invalid SMILES: {smiles}")
    if remove_deuterium:
        for atom in molecule.GetAtoms():
            if atom.GetIsotope() == 2:
                atom.SetIsotope(0)
        molecule = Chem.RemoveHs(molecule)
    return Chem.MolToSmiles(molecule, canonical=True, isomericSmiles=True)


def properties(smiles: str, pains: FilterCatalog.FilterCatalog) -> dict[str, float | int | bool]:
    molecule = Chem.MolFromSmiles(smiles)
    assert molecule is not None
    return {
        "mw": round(Descriptors.MolWt(molecule), 3),
        "clogp": round(Crippen.MolLogP(molecule), 3),
        "hbd": Lipinski.NumHDonors(molecule),
        "hba": Lipinski.NumHAcceptors(molecule),
        "rotors": Lipinski.NumRotatableBonds(molecule),
        "qed": round(QED.qed(molecule), 4),
        "sa": round(float(sascorer.calculateScore(molecule)), 4),
        "pains": pains.HasMatch(molecule),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--count", type=int, default=10)
    parser.add_argument("--include", type=int, action="append", default=[])
    parser.add_argument("--exclude", type=int, action="append", default=[])
    args = parser.parse_args()

    with args.input.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    ranked = sorted(rows, key=lambda row: (potency(row["Tyk2 JH2 IC50 (nM)"]), int(row["Compound"])))
    by_compound = {int(row["Compound"]): row for row in rows}
    missing = sorted(set(args.include) - set(by_compound))
    if missing:
        raise ValueError(f"included compounds are absent from the source CSV: {missing}")
    selected = [by_compound[number] for number in args.include if number not in args.exclude]
    selected_numbers = {int(row["Compound"]) for row in selected}
    selected.extend(
        row
        for row in ranked
        if int(row["Compound"]) not in selected_numbers and int(row["Compound"]) not in args.exclude
    )
    selected = selected[: args.count]

    args.output.mkdir(parents=True, exist_ok=True)
    pains_params = FilterCatalog.FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains = FilterCatalog.FilterCatalog(pains_params)
    manifest = []
    for row in selected:
        for variant, remove_deuterium in (("d3", False), ("h3", True)):
            smiles = canonical(row["Smile"], remove_deuterium)
            manifest.append(
                {
                    "label": f"bms_compound_{row['Compound']}_{variant}",
                    "compound": row["Compound"],
                    "variant": variant,
                    "smiles": smiles,
                    "tyk2_jh2_ic50_nm": row["Tyk2 JH2 IC50 (nM)"],
                    "ifn_alpha_ic50_nm": row["IFN-alpha IC50 (nM)"],
                    "hwb_ic50_nm": row["hWB IC50 (nM)"],
                    **properties(smiles, pains),
                    "source": "Liu et al. J Med Chem 2021, DOI 10.1021/acs.jmedchem.0c01698",
                }
            )

    with (args.output / "manifest.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=manifest[0].keys())
        writer.writeheader()
        writer.writerows(manifest)
    for variant in ("d3", "h3"):
        lines = [f"{row['smiles']} {row['label']}" for row in manifest if row["variant"] == variant]
        (args.output / f"candidates_{variant}.smi").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote {len(manifest)} variants for {len(selected)} measured compounds to {args.output}")


if __name__ == "__main__":
    main()
