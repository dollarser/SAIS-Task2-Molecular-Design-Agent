#!/usr/bin/env python3
"""Compare repeated Boltz panels by canonical molecule identity."""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

from rdkit import Chem


def canonical(smiles: str) -> str:
    return Chem.MolToSmiles(Chem.MolFromSmiles(smiles), canonical=True, isomericSmiles=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--scores", type=Path, action="append", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    panels = []
    for path in args.scores:
        panels.append(
            {
                canonical(row["smiles"]): row
                for row in csv.DictReader(path.open(encoding="utf-8"))
                if row["status"] == "ok"
            }
        )
    shared = sorted(set.intersection(*(set(panel) for panel in panels)))
    rows = []
    for smiles in shared:
        probabilities = [float(panel[smiles]["affinity_probability_binary1"]) for panel in panels]
        rewards = [float(panel[smiles]["boltz_reward_raw"]) for panel in panels]
        mean_probability = sum(probabilities) / len(probabilities)
        mean_reward = sum(rewards) / len(rewards)
        rows.append(
            {
                "smiles": smiles,
                "runs": len(panels),
                "probability_mean": mean_probability,
                "probability_sd": math.sqrt(sum((value - mean_probability) ** 2 for value in probabilities) / len(probabilities)),
                "reward_mean": mean_reward,
                "reward_sd": math.sqrt(sum((value - mean_reward) ** 2 for value in rewards) / len(rewards)),
            }
        )
    rows.sort(key=lambda row: row["reward_mean"], reverse=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print(f"compared {len(rows)} shared molecules across {len(panels)} panels")


if __name__ == "__main__":
    main()
