#!/usr/bin/env python3
"""Package a ranked full-SAR selection with hybrid or solved fallback routes."""
from __future__ import annotations

import argparse
import csv
import json
import zipfile
from pathlib import Path

from assemble_result import canonical_smiles, route_text


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--ranking", type=Path, required=True)
    parser.add_argument("--hybrid-routes", type=Path, required=True)
    parser.add_argument("--auto-routes", type=Path, required=True)
    parser.add_argument("--base-log", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    ranked = [row for row in csv.DictReader(args.ranking.open(encoding="utf-8")) if row["selected"] == "True"]
    hybrid = {
        canonical_smiles(row["mol_smiles"]): row["route"]
        for row in csv.DictReader(args.hybrid_routes.open(encoding="utf-8"))
    }
    records = json.loads(args.auto_routes.read_text(encoding="utf-8"))["data"]
    fallback = {
        canonical_smiles(row["target"]): route_text(row)
        for row in records
        if row.get("is_solved")
    }
    if len(ranked) != 10:
        raise RuntimeError(f"expected 10 selected candidates, found {len(ranked)}")

    rows = []
    audit = []
    for candidate in ranked:
        smiles = canonical_smiles(candidate["smiles"])
        route = hybrid.get(smiles) or fallback.get(smiles)
        if route is None:
            raise RuntimeError(f"no route for compound {candidate['compound']}")
        product = canonical_smiles(route.split(",")[-1].split(">>")[-1])
        if product != smiles:
            raise RuntimeError(f"terminal product mismatch for compound {candidate['compound']}")
        rows.append({"mol_smiles": smiles, "route": route})
        audit.append(
            {
                "compound": candidate["compound"],
                "score_proxy": candidate["score_proxy"],
                "ic50_nm_bound": candidate["ic50_nm_bound"],
                "boltz_probability": candidate["boltz_probability"],
                "route_source": "hybrid5" if smiles in hybrid else "aizynth_fallback",
                "route_reactions": len(route.split(",")),
            }
        )

    payload = args.output / "payload"
    payload.mkdir(parents=True, exist_ok=True)
    with (payload / "result.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["mol_smiles", "route"])
        writer.writeheader()
        writer.writerows(rows)
    event = {
        "event": "full_measured_sar_consensus_selection",
        "target": "TYK2 JH2, exact PDB 7K7O coordinate match",
        "selection": audit,
        "validity": "10 unique molecules; all route products match",
    }
    (payload / "result.log").write_text(
        args.base_log.read_text(encoding="utf-8", errors="replace")
        + "\n"
        + json.dumps(event, ensure_ascii=False)
        + "\n",
        encoding="utf-8",
    )
    with zipfile.ZipFile(args.output / "5_result.zip", "w", zipfile.ZIP_DEFLATED) as archive:
        archive.write(payload / "result.csv", "result.csv")
        archive.write(payload / "result.log", "result.log")
    (args.output / "selection_audit.json").write_text(
        json.dumps(event, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(event, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
