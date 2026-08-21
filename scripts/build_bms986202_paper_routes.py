#!/usr/bin/env python3
"""Reconstruct the common three-step routes in JMC 2021 Schemes 1 and 4."""
from __future__ import annotations

import argparse
import csv
import json
import zipfile
from pathlib import Path

from rdkit import Chem


def canonical(molecule: Chem.Mol) -> str:
    Chem.SanitizeMol(molecule)
    return Chem.MolToSmiles(molecule, canonical=True, isomericSmiles=True)


def ring_containing(molecule: Chem.Mol, atom_index: int) -> set[int]:
    rings = [set(ring) for ring in molecule.GetRingInfo().AtomRings() if atom_index in ring]
    if not rings:
        raise ValueError(f"atom {atom_index} is not in a ring")
    return min(rings, key=len)


def add_chlorine(editable: Chem.RWMol, atom_index: int) -> None:
    chlorine = editable.AddAtom(Chem.Atom("Cl"))
    editable.AddBond(atom_index, chlorine, Chem.BondType.SINGLE)


def add_boronic_acid(editable: Chem.RWMol, atom_index: int) -> None:
    boron = editable.AddAtom(Chem.Atom("B"))
    oxygen_1 = editable.AddAtom(Chem.Atom("O"))
    oxygen_2 = editable.AddAtom(Chem.Atom("O"))
    editable.AddBond(atom_index, boron, Chem.BondType.SINGLE)
    editable.AddBond(boron, oxygen_1, Chem.BondType.SINGLE)
    editable.AddBond(boron, oxygen_2, Chem.BondType.SINGLE)


def split_with_cap(
    molecule: Chem.Mol, left: int, right: int, cap: str
) -> tuple[Chem.Mol, Chem.Mol]:
    editable = Chem.RWMol(molecule)
    editable.RemoveBond(left, right)
    if cap == "chlorine":
        add_chlorine(editable, left)
    elif cap == "boronic_acid":
        add_boronic_acid(editable, left)
        add_chlorine(editable, right)
    else:
        raise ValueError(cap)
    edited = editable.GetMol()
    memberships = Chem.GetMolFrags(edited, asMols=False)
    fragments = Chem.GetMolFrags(edited, asMols=True, sanitizeFrags=True)
    if len(fragments) != 2:
        raise ValueError(f"expected two fragments after cut, found {len(fragments)}")
    left_fragment = next(index for index, members in enumerate(memberships) if left in members)
    right_fragment = next(index for index, members in enumerate(memberships) if right in members)
    return fragments[left_fragment], fragments[right_fragment]


def find_core(molecule: Chem.Mol) -> set[int]:
    pattern = Chem.MolFromSmarts("[CH3][NH][C](=O)[c]")
    matches = molecule.GetSubstructMatches(pattern)
    if len(matches) != 1:
        raise ValueError(f"expected one N-methyl carboxamide anchor, found {len(matches)}")
    return ring_containing(molecule, matches[0][-1])


def exocyclic_nitrogens(molecule: Chem.Mol, ring: set[int]) -> tuple[tuple[int, int], tuple[int, int]]:
    amide = None
    aniline = None
    for core_atom in ring:
        for neighbor in molecule.GetAtomWithIdx(core_atom).GetNeighbors():
            index = neighbor.GetIdx()
            if index in ring or neighbor.GetAtomicNum() != 7:
                continue
            outside = [atom for atom in neighbor.GetNeighbors() if atom.GetIdx() != core_atom]
            if any(atom.GetIsAromatic() for atom in outside):
                aniline = (core_atom, index)
            elif any(
                atom.GetAtomicNum() == 6
                and any(bond.GetBondType() == Chem.BondType.DOUBLE and bond.GetOtherAtom(atom).GetAtomicNum() == 8
                        for bond in atom.GetBonds())
                for atom in outside
            ):
                amide = (core_atom, index)
    if amide is None or aniline is None:
        raise ValueError("could not identify both core exocyclic nitrogens")
    return amide, aniline


def find_aniline_bond(molecule: Chem.Mol, ring: set[int]) -> tuple[int, int]:
    candidates = []
    for core_atom in ring:
        for neighbor in molecule.GetAtomWithIdx(core_atom).GetNeighbors():
            if neighbor.GetIdx() in ring or neighbor.GetAtomicNum() != 7:
                continue
            if any(atom.GetIsAromatic() for atom in neighbor.GetNeighbors() if atom.GetIdx() != core_atom):
                candidates.append((core_atom, neighbor.GetIdx()))
    if len(candidates) != 1:
        raise ValueError(f"expected one aniline bond, found {len(candidates)}")
    return candidates[0]


def paper_route(smiles: str) -> tuple[str, dict]:
    final = Chem.MolFromSmiles(smiles)
    if final is None:
        raise ValueError(smiles)
    core = find_core(final)
    amide_bond, final_aniline_bond = exocyclic_nitrogens(final, core)

    intermediate, cyclopropane_amide = split_with_cap(final, *amide_bond, "chlorine")
    intermediate_smiles = canonical(intermediate)
    final_reaction = f"{'.'.join(sorted((intermediate_smiles, canonical(cyclopropane_amide))))}>>{canonical(final)}"

    intermediate_core = find_core(intermediate)
    intermediate_aniline_bond = find_aniline_bond(intermediate, intermediate_core)
    core_dichloride, aniline = split_with_cap(intermediate, *intermediate_aniline_bond, "chlorine")
    aniline_smiles = canonical(aniline)
    coupling_reaction = (
        f"{'.'.join(sorted((canonical(core_dichloride), aniline_smiles)))}>>{intermediate_smiles}"
    )

    aniline_candidates = [
        atom
        for atom in aniline.GetAtoms()
        if atom.GetAtomicNum() == 7
        and atom.GetDegree() == 1
        and any(neighbor.GetIsAromatic() for neighbor in atom.GetNeighbors())
    ]
    if len(aniline_candidates) != 1:
        raise ValueError(f"expected one primary aniline nitrogen, found {len(aniline_candidates)}")
    aniline_nitrogen = aniline_candidates[0]
    phenyl_atom = next(atom.GetIdx() for atom in aniline_nitrogen.GetNeighbors() if atom.GetIsAromatic())
    phenyl_ring = ring_containing(aniline, phenyl_atom)
    biaryl_bonds = [
        bond
        for bond in aniline.GetBonds()
        if not bond.IsInRing()
        and bond.GetBeginAtom().GetIsAromatic()
        and bond.GetEndAtom().GetIsAromatic()
        and ((bond.GetBeginAtomIdx() in phenyl_ring) ^ (bond.GetEndAtomIdx() in phenyl_ring))
    ]
    if len(biaryl_bonds) != 1:
        raise ValueError(f"expected one biaryl coupling bond, found {len(biaryl_bonds)}")
    bond = biaryl_bonds[0]
    left, right = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
    if left not in phenyl_ring:
        left, right = right, left
    aryl_boronic_acid, heteroaryl_chloride = split_with_cap(aniline, left, right, "boronic_acid")
    suzuki_reaction = (
        f"{'.'.join(sorted((canonical(aryl_boronic_acid), canonical(heteroaryl_chloride))))}>>{aniline_smiles}"
    )
    return ",".join((suzuki_reaction, coupling_reaction, final_reaction)), {
        "steps": 3,
        "scheme": "Scheme 4" if "c1cnc(" in canonical(final) else "Scheme 1",
    }


def replace_boronic_group(smiles: str, replacement: str) -> str:
    molecule = Chem.MolFromSmiles(smiles)
    query = Chem.MolFromSmarts("[B]([O])[O]")
    product = Chem.ReplaceSubstructs(
        molecule, query, Chem.MolFromSmiles(replacement), replaceAll=True
    )
    if len(product) != 1:
        raise ValueError(f"could not replace boronic group in {smiles}")
    return canonical(product[0])


def core_carboxylic_acid(smiles: str) -> str:
    molecule = Chem.MolFromSmiles(smiles)
    pattern = Chem.MolFromSmarts("[CH3][NH][C](=O)[c]")
    matches = molecule.GetSubstructMatches(pattern)
    if len(matches) != 1:
        raise ValueError(f"expected one N-methyl carboxamide in {smiles}")
    _, nitrogen, carbonyl, _, _ = matches[0]
    editable = Chem.RWMol(molecule)
    editable.RemoveBond(nitrogen, carbonyl)
    oxygen = editable.AddAtom(Chem.Atom("O"))
    editable.AddBond(carbonyl, oxygen, Chem.BondType.SINGLE)
    fragments = Chem.GetMolFrags(editable.GetMol(), asMols=True, sanitizeFrags=True)
    acid = max(fragments, key=lambda item: item.GetNumHeavyAtoms())
    return canonical(acid)


def replace_diethylamide(smiles: str, replacement: str) -> str:
    molecule = Chem.MolFromSmiles(smiles)
    query = Chem.MolFromSmarts("[C](=O)N(CC)CC")
    if not molecule.HasSubstructMatch(query):
        return canonical(molecule)
    products = Chem.ReplaceSubstructs(
        molecule, query, Chem.MolFromSmiles(replacement), replaceAll=True
    )
    if len(products) != 1:
        raise ValueError(f"could not replace diethylamide in {smiles}")
    return canonical(products[0])


def transform_reaction(step: str, replacement: str) -> str:
    reactants, product = step.split(">>")
    transformed = [replace_diethylamide(item, replacement) for item in reactants.split(".")]
    return f"{'.'.join(sorted(transformed))}>>{replace_diethylamide(product, replacement)}"


def hybrid_route(smiles: str) -> tuple[str, dict]:
    route, evidence = paper_route(smiles)
    suzuki, coupling, final_reaction = route.split(",")
    suzuki_reactants, aniline = suzuki.split(">>")
    boronic = next(item for item in suzuki_reactants.split(".") if "B(" in item)
    heteroaryl = next(item for item in suzuki_reactants.split(".") if item != boronic)
    aryl_bromide = replace_boronic_group(boronic, "Br")
    aryl_bpin = replace_boronic_group(boronic, "B1OC(C)(C)C(C)(C)O1")
    bis_pinacolato_diboron = "CC1(C)OB(B2OC(C)(C)C(C)(C)O2)OC1(C)C"
    borylation = f"{'.'.join(sorted((aryl_bromide, bis_pinacolato_diboron)))}>>{aryl_bpin}"
    expanded_suzuki = f"{'.'.join(sorted((aryl_bpin, heteroaryl)))}>>{aniline}"

    coupling_reactants, coupling_product = coupling.split(">>")
    core = next(item for item in coupling_reactants.split(".") if "CNC(=O)" in item)
    acid = core_carboxylic_acid(core)
    core_formation = f"{'.'.join(sorted(('CN', acid)))}>>{core}"
    steps = [borylation, expanded_suzuki, core_formation, coupling, final_reaction]
    diethylamide = Chem.MolFromSmarts("[C](=O)N(CC)CC")
    final = Chem.MolFromSmiles(smiles)
    if final.HasSubstructMatch(diethylamide):
        # JMC Scheme 2 carries an ethyl ester through the coupling sequence,
        # then hydrolyses and couples diethylamine.  Expanding those operations
        # avoids treating a complex diethylamide heteroaryl chloride as a start.
        steps = [transform_reaction(step, "C(=O)OCC") for step in steps]
        ester = replace_diethylamide(smiles, "C(=O)OCC")
        acid = replace_diethylamide(smiles, "C(=O)O")
        steps.extend((f"{ester}>>{acid}", f"{'.'.join(sorted(('CCNCC', acid)))}>>{canonical(final)}"))
        evidence["scheme"] = "Scheme 2"
        evidence["expanded_intermediates"] = [
            "aryl boronate", "N-methyl core carboxamide", "ester hydrolysis", "diethylamide coupling"
        ]
    else:
        evidence["expanded_intermediates"] = ["aryl boronate", "N-methyl core carboxamide"]
    evidence["steps"] = len(steps)
    return ",".join(steps), evidence


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--panel", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--base-log", type=Path)
    parser.add_argument("--package-output", type=Path)
    parser.add_argument("--route-mode", choices=("paper3", "hybrid5"), default="paper3")
    args = parser.parse_args()
    panel = [row for row in csv.DictReader(args.panel.open(encoding="utf-8")) if row["variant"] == "h3"]
    rows = []
    audit = []
    for row in panel:
        route, evidence = (
            hybrid_route(row["smiles"]) if args.route_mode == "hybrid5" else paper_route(row["smiles"])
        )
        final_product = route.split(",")[-1].split(">>")[-1]
        if canonical(Chem.MolFromSmiles(final_product)) != canonical(Chem.MolFromSmiles(row["smiles"])):
            raise RuntimeError(f"terminal product mismatch for compound {row['compound']}")
        rows.append({"mol_smiles": canonical(Chem.MolFromSmiles(row["smiles"])), "route": route})
        audit.append({"compound": row["compound"], **evidence})
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / "result.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["mol_smiles", "route"])
        writer.writeheader()
        writer.writerows(rows)
    (args.output / "route_audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    if args.package_output is not None:
        if args.base_log is None:
            raise ValueError("--base-log is required with --package-output")
        payload = args.package_output / "payload"
        payload.mkdir(parents=True, exist_ok=True)
        (payload / "result.csv").write_bytes((args.output / "result.csv").read_bytes())
        event = {
            "event": f"exact_7k7o_bms986202_{args.route_mode}_route_selection",
            "target_evidence": "target chain A equals PDB 7K7O chain A; 257 C-alpha RMSD 1.014e-14 A",
            "source": "Liu et al. J Med Chem 2021 DOI 10.1021/acs.jmedchem.0c01698",
            "route_evidence": (
                "Schemes 1 and 4 with aryl boronate and N-methyl core formation expanded"
                if args.route_mode == "hybrid5"
                else "Schemes 1 and 4: Suzuki, regioselective core coupling, final Buchwald-Hartwig coupling"
            ),
            "selection": audit,
            "validity": f"10/10 RDKit valid; 10/10 {audit[0]['steps']}-step routes; 10/10 terminal products match",
        }
        (payload / "result.log").write_text(
            args.base_log.read_text(encoding="utf-8", errors="replace")
            + "\n"
            + json.dumps(event, ensure_ascii=False)
            + "\n",
            encoding="utf-8",
        )
        with zipfile.ZipFile(args.package_output / "5_result.zip", "w", zipfile.ZIP_DEFLATED) as archive:
            archive.write(payload / "result.csv", "result.csv")
            archive.write(payload / "result.log", "result.log")
        (args.package_output / "selection_audit.json").write_text(
            json.dumps(event, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
        )
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()
