#!/usr/bin/env python3
"""Collect Boltz-2 affinity outputs and join them to an input manifest."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path


def find_one(root: Path, pattern: str) -> Path | None:
    matches = sorted(root.rglob(pattern))
    if not matches:
        return None
    if len(matches) > 1:
        raise RuntimeError(f"expected at most one {pattern} under {root}, found {len(matches)}")
    return matches[0]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--predictions", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    with args.manifest.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))

    output_rows = []
    for row in rows:
        query_root = args.predictions / row["query_id"]
        affinity_path = find_one(query_root, "affinity_*.json")
        confidence_path = find_one(query_root, "confidence_*.json")
        result = dict(row)
        result["status"] = "missing"
        if affinity_path is not None:
            affinity = json.loads(affinity_path.read_text(encoding="utf-8"))
            confidence = (
                json.loads(confidence_path.read_text(encoding="utf-8"))
                if confidence_path is not None
                else {}
            )
            value = float(affinity["affinity_pred_value1"])
            probability = float(affinity["affinity_probability_binary1"])
            # This is the continuous part of the official SynFlowNet-Boltz reward.
            # The Lilly medicinal-chemistry gate is applied later to avoid hiding
            # the raw model signal during calibration.
            result.update(
                {
                    "status": "ok",
                    "affinity_pred_value1": value,
                    "affinity_probability_binary1": probability,
                    "boltz_reward_raw": max(0.0, (-value + 2.0) / 4.0) * probability,
                    "confidence_score": confidence.get("confidence_score", ""),
                }
            )
        output_rows.append(result)

    fieldnames = [
        "query_id",
        "label",
        "smiles",
        "source",
        "status",
        "affinity_pred_value1",
        "affinity_probability_binary1",
        "boltz_reward_raw",
        "confidence_score",
    ]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(output_rows)

    completed = sum(row["status"] == "ok" for row in output_rows)
    print(f"collected {completed}/{len(output_rows)} rows into {args.output}")


if __name__ == "__main__":
    main()
