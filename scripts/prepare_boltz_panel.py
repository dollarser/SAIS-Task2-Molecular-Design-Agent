#!/usr/bin/env python3
"""Build auditable Boltz-2 affinity inputs from CSV/SMILES candidate panels."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import yaml
from rdkit import Chem


THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def canonical(smiles: str) -> str:
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        raise ValueError(f"invalid SMILES: {smiles}")
    return Chem.MolToSmiles(molecule, canonical=True, isomericSmiles=True)


def pdb_sequence(path: Path, chain: str) -> str:
    residues: list[str] = []
    seen: set[tuple[str, str]] = set()
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith("ATOM") or line[21].strip() != chain:
            continue
        key = (line[22:26], line[26])
        if key in seen:
            continue
        seen.add(key)
        name = line[17:20].strip()
        if name in THREE_TO_ONE:
            residues.append(THREE_TO_ONE[name])
    return "".join(residues)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--csv", type=Path, action="append", default=[])
    parser.add_argument("--smi", type=Path, action="append", default=[])
    parser.add_argument("--extra", action="append", default=[], metavar="LABEL=SMILES")
    parser.add_argument("--sequence", required=True)
    parser.add_argument("--target-pdb", type=Path)
    parser.add_argument("--target-chain", default="A")
    parser.add_argument(
        "--msa",
        required=True,
        help="MSA path, 'empty' to disable the MSA, or 'server' to omit the field for --use_msa_server",
    )
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    if args.target_pdb is not None:
        observed = pdb_sequence(args.target_pdb, args.target_chain)
        if observed != args.sequence:
            raise ValueError(
                f"Boltz sequence does not match {args.target_pdb} chain {args.target_chain}: "
                f"YAML={len(args.sequence)} aa, PDB={len(observed)} aa"
            )

    entries: list[tuple[str, str, str]] = []
    for path in args.csv:
        with path.open(newline="", encoding="utf-8") as handle:
            for index, row in enumerate(csv.DictReader(handle)):
                entries.append((f"{path.stem}_{index:03d}", row["mol_smiles"], str(path)))
    for path in args.smi:
        for index, line in enumerate(path.read_text(encoding="utf-8").splitlines()):
            fields = line.strip().split(maxsplit=1)
            smiles = fields[0] if fields else ""
            if smiles:
                label = fields[1] if len(fields) == 2 else f"{path.stem}_{index:03d}"
                entries.append((label, smiles, str(path)))
    for item in args.extra:
        label, separator, smiles = item.partition("=")
        if not separator:
            raise ValueError(f"--extra must be LABEL=SMILES, got {item}")
        entries.append((label, smiles, "command_line"))

    args.output.mkdir(parents=True, exist_ok=True)
    inputs = args.output / "inputs"
    inputs.mkdir(exist_ok=True)
    seen: set[str] = set()
    rows = []
    for label, raw_smiles, source in entries:
        smiles = canonical(raw_smiles)
        if smiles in seen:
            continue
        seen.add(smiles)
        query_id = f"query_{len(rows):03d}"
        protein = {"id": "A", "sequence": args.sequence}
        if args.msa == "empty":
            protein["msa"] = "empty"
        elif args.msa != "server":
            protein["msa"] = str(Path(args.msa).resolve())
        document = {
            "version": 1,
            "sequences": [
                {"protein": protein},
                {"ligand": {"id": "B", "smiles": smiles}},
            ],
            "properties": [{"affinity": {"binder": "B"}}],
        }
        (inputs / f"{query_id}.yaml").write_text(yaml.safe_dump(document, sort_keys=False), encoding="utf-8")
        rows.append({"query_id": query_id, "label": label, "smiles": smiles, "source": source})

    with (args.output / "manifest.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["query_id", "label", "smiles", "source"])
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {len(rows)} unique Boltz-2 inputs to {inputs}")


if __name__ == "__main__":
    main()
