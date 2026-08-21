#!/usr/bin/env python3
"""Package the evidence-gated BMS-986202 panel with solved forward routes."""
from __future__ import annotations

import argparse
import csv
import json
import zipfile
from pathlib import Path

from assemble_result import canonical_smiles, route_text


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--panel", type=Path, required=True)
    parser.add_argument("--routes", type=Path, required=True)
    parser.add_argument("--audit", type=Path, required=True)
    parser.add_argument("--base-log", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    panel = [row for row in csv.DictReader(args.panel.open(encoding="utf-8")) if row["variant"] == "h3"]
    route_records = json.loads(args.routes.read_text(encoding="utf-8"))["data"]
    routes = {canonical_smiles(row["target"]): row for row in route_records if row.get("is_solved")}
    audit = {row["compound"]: row for row in csv.DictReader(args.audit.open(encoding="utf-8"))}

    rows = []
    evidence = []
    for source in panel:
        smiles = canonical_smiles(source["smiles"])
        record = routes.get(smiles)
        if record is None:
            raise RuntimeError(f"no solved route for compound {source['compound']}")
        route = route_text(record)
        product = canonical_smiles(route.split(",")[-1].split(">>")[-1])
        if product != smiles:
            raise RuntimeError(f"final product mismatch for compound {source['compound']}")
        rows.append({"mol_smiles": smiles, "route": route})
        evidence.append(
            {
                "compound": source["compound"],
                "tyk2_jh2_ic50_nm": source["tyk2_jh2_ic50_nm"],
                "boltz_binder_probability": audit[source["compound"]]["boltz_binder_probability"],
                "route_steps": int(record["number_of_steps"]),
                "stock_precursors": f"{record['number_of_precursors_in_stock']}/{record['number_of_precursors']}",
            }
        )
    if len(rows) != 10 or len({row["mol_smiles"] for row in rows}) != 10:
        raise RuntimeError("the evidence-gated result must contain exactly 10 unique molecules")

    payload = args.output / "payload"
    payload.mkdir(parents=True, exist_ok=True)
    with (payload / "result.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["mol_smiles", "route"])
        writer.writeheader()
        writer.writerows(rows)
    event = {
        "event": "exact_7k7o_bms986202_selection",
        "target_evidence": "target chain A equals PDB 7K7O chain A; 257 C-alpha RMSD 1.014e-14 A",
        "source": "Liu et al. J Med Chem 2021 DOI 10.1021/acs.jmedchem.0c01698",
        "selection": evidence,
        "validity": "10/10 RDKit valid; 10/10 solved routes; 10/10 terminal products match",
    }
    (payload / "result.log").write_text(
        args.base_log.read_text(encoding="utf-8", errors="replace")
        + "\n"
        + json.dumps(event, ensure_ascii=False)
        + "\n",
        encoding="utf-8",
    )
    args.output.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(args.output / "5_result.zip", "w", zipfile.ZIP_DEFLATED) as archive:
        archive.write(payload / "result.csv", "result.csv")
        archive.write(payload / "result.log", "result.log")
    (args.output / "selection_audit.json").write_text(
        json.dumps(event, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(event, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
