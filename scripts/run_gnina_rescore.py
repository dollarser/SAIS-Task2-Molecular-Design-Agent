#!/usr/bin/env python3
"""Dock a SMILES shortlist with GNINA and retain parser-independent raw logs."""
from __future__ import annotations

import argparse
import csv
import subprocess
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem


def make_sdf(smiles: str, output: Path, seed: int) -> None:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if mol is None or AllChem.EmbedMolecule(mol, randomSeed=seed, useRandomCoords=True) != 0:
        raise ValueError("RDKit 3D embedding failed")
    AllChem.MMFFOptimizeMolecule(mol, maxIters=300)
    writer = Chem.SDWriter(str(output))
    writer.write(mol)
    writer.close()


def best_pose_values(pose_path: Path) -> tuple[str, str, str]:
    """Read GNINA's structured SDF properties instead of version-specific stdout."""
    poses = [mol for mol in Chem.SDMolSupplier(str(pose_path), removeHs=False) if mol is not None]
    if not poses:
        raise ValueError("GNINA produced no readable docked pose")
    best = poses[0]
    return (
        best.GetProp("CNNaffinity") if best.HasProp("CNNaffinity") else "",
        best.GetProp("CNNscore") if best.HasProp("CNNscore") else "",
        best.GetProp("minimizedAffinity") if best.HasProp("minimizedAffinity") else "",
    )


def write_scores(path: Path, rows: list[dict]) -> None:
    temporary = path.with_suffix(".csv.tmp")
    with temporary.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--smiles", type=Path, required=True)
    parser.add_argument("--receptor", type=Path, required=True)
    parser.add_argument("--gnina", type=Path, required=True)
    parser.add_argument("--center", nargs=3, type=float, required=True)
    parser.add_argument("--box-size", type=float, default=22.0)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=20260814)
    parser.add_argument("--exhaustiveness", type=int, default=8)
    parser.add_argument("--cpu", type=int, default=8)
    parser.add_argument("--no-gpu", action="store_true", help="force CPU CNN scoring for unsupported GPU binaries")
    parser.add_argument("--docker-image", help="run GNINA inside this GPU-enabled Docker image")
    parser.add_argument("--docker-gpu", default="5", help="GPU ordinal passed to Docker when using --docker-image")
    parser.add_argument("--num-shards", type=int, default=1)
    parser.add_argument("--shard-index", type=int, default=0)
    args = parser.parse_args()
    if not 0 <= args.shard_index < args.num_shards:
        raise ValueError("--shard-index must be in [0, --num-shards)")

    args.output.mkdir(parents=True, exist_ok=True)
    rows = []
    for index, line in enumerate(args.smiles.read_text(encoding="utf-8").splitlines()):
        if index % args.num_shards != args.shard_index:
            continue
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        fields = line.split(maxsplit=1)
        smiles = fields[0]
        label = fields[1] if len(fields) == 2 else f"candidate_{index:03d}"
        ligand = args.output / f"{index:03d}.sdf"
        pose = args.output / f"{index:03d}_docked.sdf"
        log = args.output / f"{index:03d}.log"
        row = {"index": index, "label": label, "smiles": smiles, "cnn_affinity": "", "cnn_score": "",
               "vina_affinity": "", "error": ""}
        try:
            make_sdf(smiles, ligand, args.seed + index)
            gnina_command = ["--receptor", str(args.receptor), "--ligand", str(ligand),
                       "--center_x", str(args.center[0]), "--center_y", str(args.center[1]),
                       "--center_z", str(args.center[2]), "--size_x", str(args.box_size),
                       "--size_y", str(args.box_size), "--size_z", str(args.box_size),
                       "--exhaustiveness", str(args.exhaustiveness), "--seed", str(args.seed + index),
                       "--cpu", str(args.cpu),
                       "--cnn_scoring", "rescore", "--out", str(pose)]
            if args.docker_image:
                workspace = Path.cwd()
                command = ["docker", "run", "--rm", "--gpus", f"device={args.docker_gpu}",
                           "-v", f"{workspace}:/workspace", "-w", "/workspace", args.docker_image, *gnina_command]
            else:
                command = [str(args.gnina), *gnina_command]
            if args.no_gpu:
                command.append("--no_gpu")
            run = subprocess.run(command, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                 timeout=300, check=False)
            log.write_text(run.stdout, encoding="utf-8")
            if run.returncode:
                raise RuntimeError(f"GNINA exit {run.returncode}")
            row["cnn_affinity"], row["cnn_score"], row["vina_affinity"] = best_pose_values(pose)
        except Exception as error:
            row["error"] = f"{type(error).__name__}: {error}"
        rows.append(row)
        write_scores(args.output / "gnina_scores.csv", rows)


if __name__ == "__main__":
    main()
