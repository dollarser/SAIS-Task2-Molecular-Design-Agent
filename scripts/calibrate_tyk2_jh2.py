#!/usr/bin/env python3
"""Map a public TYK2-JH2 co-crystal pocket onto the blind target.

The blind protein is never replaced: its C-alpha atoms are aligned to the
public reference structure, then the *public* co-crystal ligand is transformed
into the blind structure's frame.  The resulting centroid is an auditable
docking-box calibration point and not a submitted ligand library.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser, Superimposer


def ca_by_residue(structure) -> dict[tuple[str, int, str], object]:
    atoms: dict[tuple[str, int, str], object] = {}
    for model in structure:
        for chain in model:
            for residue in chain:
                if residue.id[0] == " " and "CA" in residue:
                    atoms[(chain.id, residue.id[1], residue.resname)] = residue["CA"]
        break
    return atoms


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--target", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--ligand", default="ZOI")
    parser.add_argument(
        "--ligand-template-sdf",
        type=Path,
        help="Optional ideal SDF whose atom order matches the PDB component; "
        "writes a bonded SDF in the target coordinate frame.",
    )
    parser.add_argument("--reference-chain", default="A")
    parser.add_argument("--target-chain", default="A")
    args = parser.parse_args()

    parser_pdb = PDBParser(QUIET=True)
    target = parser_pdb.get_structure("target", args.target)
    reference = parser_pdb.get_structure("reference", args.reference)
    target_ca = ca_by_residue(target)
    ref_ca = ca_by_residue(reference)
    # The experimental construct has identical JH2 residue numbers after its
    # short N-terminal construct extension; restrict matching to protein name
    # and number so non-identical construct residues cannot anchor the fit.
    keys = sorted(set(target_ca) & set(ref_ca), key=lambda key: key[1])
    if len(keys) < 30:
        raise RuntimeError(f"only {len(keys)} matched C-alpha atoms; expected a TYK2 JH2 overlap")
    fixed = [target_ca[key] for key in keys]
    moving = [ref_ca[key] for key in keys]
    superimposer = Superimposer()
    superimposer.set_atoms(fixed, moving)  # maps reference coordinates -> target coordinates
    rotation, translation = superimposer.rotran

    ligands = []
    for residue in reference[0][args.reference_chain]:
        if residue.resname == args.ligand:
            ligands.append(residue)
    if not ligands:
        raise RuntimeError(f"no {args.ligand} ligand in reference chain {args.reference_chain}")
    ligand = ligands[0]
    transformed = []
    for atom in ligand.get_atoms():
        coord = np.dot(atom.coord, rotation) + translation
        transformed.append((atom.name, atom.element.strip() or atom.name[0], coord))
    center = np.mean([coord for _, _, coord in transformed], axis=0)

    args.output.mkdir(parents=True, exist_ok=True)
    pdb_lines = []
    for serial, (name, element, coord) in enumerate(transformed, 1):
        pdb_lines.append(
            f"HETATM{serial:5d} {name:>4s} {args.ligand:>3s} {args.target_chain}{901:4d}    "
            f"{coord[0]:8.3f}{coord[1]:8.3f}{coord[2]:8.3f}  1.00  0.00          {element:>2s}\n"
        )
    (args.output / f"{args.ligand}_aligned_to_target.pdb").write_text("".join(pdb_lines) + "END\n", encoding="utf-8")
    aligned_sdf = None
    if args.ligand_template_sdf is not None:
        from rdkit import Chem

        # RCSB coordinate files are inconsistent about retaining ligand
        # hydrogens.  Load the CCD template both ways and select the atom count
        # represented by the experimental PDB instead of rejecting otherwise
        # valid co-crystals that contain heavy atoms only.
        templates = []
        for remove_hs in (False, True):
            supplier = Chem.SDMolSupplier(str(args.ligand_template_sdf), removeHs=remove_hs)
            candidate = supplier[0] if supplier else None
            if candidate is not None:
                templates.append(candidate)
        template = next(
            (candidate for candidate in templates if candidate.GetNumAtoms() == len(transformed)),
            None,
        )
        if template is None:
            counts = sorted({candidate.GetNumAtoms() for candidate in templates})
            raise RuntimeError(f"template/PDB atom mismatch: {counts} != {len(transformed)}")
        conformer = template.GetConformer()
        for index, (_, _, coord) in enumerate(transformed):
            conformer.SetAtomPosition(index, tuple(float(value) for value in coord))
        aligned_sdf = args.output / f"{args.ligand}_aligned_to_target.sdf"
        writer = Chem.SDWriter(str(aligned_sdf))
        writer.write(template)
        writer.close()
    report = {
        "method": "C-alpha least-squares alignment: reference structure to blind target",
        "reference": str(args.reference), "target": str(args.target), "ligand": args.ligand,
        "reference_chain": args.reference_chain, "target_chain": args.target_chain,
        "matched_ca": len(keys), "matched_residue_range": [keys[0][1], keys[-1][1]],
        "ca_rmsd_angstrom": superimposer.rms,
        "docking_center": [round(float(value), 4) for value in center],
        "aligned_ligand_pdb": f"{args.ligand}_aligned_to_target.pdb",
        "aligned_ligand_sdf": aligned_sdf.name if aligned_sdf is not None else None,
    }
    (args.output / "calibration.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
