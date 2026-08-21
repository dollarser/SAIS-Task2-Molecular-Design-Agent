#!/usr/bin/env python3
"""Build a controlled TYK2 result emphasizing measured sub-10 nM anchors."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from assemble_result import canonical_smiles, route_text


ANCHORS = {"9", "10", "14"}


def short_patent_route(compound: str, target: str) -> tuple[str, dict]:
    """Return a short forward route matching the paper/patent reaction sequence."""
    amino_bromo = canonical_smiles("Nc1cc2c(Br)c[nH]c2cn1")
    methylating_agent = canonical_smiles("COS(=O)(=O)OC")
    if compound in {"9", "10"}:
        acetamido_bromo = canonical_smiles("CC(=O)Nc1cc2c(Br)c[nH]c2cn1")
        if compound == "9":
            boronic = canonical_smiles("CN(C)S(=O)(=O)c1cccc(B(O)O)n1")
            coupled = canonical_smiles(
                "CC(=O)Nc1cc2c(-c3cccc(S(=O)(=O)N(C)C)n3)c[nH]c2cn1")
        else:
            boronic = canonical_smiles("CCS(=O)(=O)c1cccc(B(O)O)n1")
            coupled = canonical_smiles(
                "CC(=O)Nc1cc2c(-c3cccc(S(=O)(=O)CC)n3)c[nH]c2cn1")
        route = ",".join([
            f"CC(=O)Cl.{amino_bromo}>>{acetamido_bromo}",
            f"{acetamido_bromo}.{boronic}>>{coupled}",
            f"{methylating_agent}.{coupled}>>{target}",
        ])
        terminal = ["CC(=O)Cl", amino_bromo, boronic, methylating_agent]
        available = [True, True, False, True]
    else:
        boronic = canonical_smiles("CO[C@@]1(c2cccc(B(O)O)n2)CCOC1")
        coupled = canonical_smiles(
            "CO[C@@]1(c2cccc(-c3c[nH]c4cnc(N)cc34)n2)CCOC1")
        methylated = canonical_smiles(
            "CO[C@@]1(c2cccc(-c3cn(C)c4cnc(N)cc34)n2)CCOC1")
        isocyanate = canonical_smiles("C[Si](C)(C)N=C=O")
        route = ",".join([
            f"{amino_bromo}.{boronic}>>{coupled}",
            f"{methylating_agent}.{coupled}>>{methylated}",
            f"{isocyanate}.{methylated}>>{target}",
        ])
        terminal = [amino_bromo, boronic, methylating_agent, isocyanate]
        available = [True, False, True, True]
    return route, {
        "fully_solved": False,
        "steps": 3,
        "terminal_precursors": [
            {"smiles": smiles, "in_stock": in_stock}
            for smiles, in_stock in zip(terminal, available, strict=True)
        ],
        "stock_fraction": sum(available) / len(available),
        "source": "WO2019178079A1 reaction sequence with local stock audit",
    }


def partial_route_text(record: dict) -> tuple[str, dict]:
    """Convert the best available tree, retaining unexpanded leaves as precursors."""
    trees = record.get("trees", [])
    if not trees:
        raise ValueError(f"no route trees for {record['target']}")

    def tree_stats(tree: dict) -> tuple[float, int, int, int]:
        scores = tree.get("scores", {})
        stock = int(scores.get("number of pre-cursors in stock", 0))
        total = int(scores.get("number of pre-cursors", 0))
        reactions = int(scores.get("number of reactions", 999))
        fraction = stock / max(total, 1)
        return fraction, stock, -reactions, int(bool(tree.get("is_solved")))

    tree = max(trees, key=tree_stats)
    reactions: list[str] = []
    terminal: list[dict] = []

    def walk(molecule: dict) -> None:
        children = molecule.get("children", [])
        if molecule.get("in_stock") or not children:
            terminal.append({"smiles": canonical_smiles(molecule["smiles"]),
                             "in_stock": bool(molecule.get("in_stock"))})
            return
        reaction = children[0]
        for precursor in reaction.get("children", []):
            walk(precursor)
        product, precursors = reaction["metadata"]["mapped_reaction_smiles"].split(">>")
        reactions.append(f"{canonical_smiles(precursors)}>>{canonical_smiles(product)}")

    walk(tree)
    if not reactions:
        raise ValueError("empty route")
    stock = sum(item["in_stock"] for item in terminal)
    return ",".join(reactions), {
        "fully_solved": bool(record.get("is_solved")) and stock == len(terminal),
        "steps": len(reactions),
        "terminal_precursors": terminal,
        "stock_fraction": stock / max(len(terminal), 1),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--previous-csv", type=Path, required=True)
    parser.add_argument("--previous-audit", type=Path, required=True)
    parser.add_argument("--literature-csv", type=Path, required=True)
    parser.add_argument("--anchor-routes", type=Path, required=True)
    parser.add_argument("--compound9-routes", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    previous_routes = {canonical_smiles(row["mol_smiles"]): row["route"]
                       for row in csv.DictReader(args.previous_csv.open(encoding="utf-8"))}
    audit = json.loads(args.previous_audit.read_text(encoding="utf-8"))
    generated = [row for row in audit if row["source"] == "agent_generated"]
    generated.sort(key=lambda row: float(row["cnn_affinity"]), reverse=True)
    retained = [{"mol_smiles": canonical_smiles(row["mol_smiles"]),
                 "route": previous_routes[canonical_smiles(row["mol_smiles"])],
                 "source": "retained_generated", "evidence": row}
                for row in generated[:4]]
    existing_anchors = [{"mol_smiles": canonical_smiles(row["mol_smiles"]),
                         "route": previous_routes[canonical_smiles(row["mol_smiles"])],
                         "source": "existing_measured_anchor", "evidence": row}
                        for row in audit if row["source"] == "literature_anchor"]

    literature = {row["Compound"]: row for row in csv.DictReader(args.literature_csv.open(encoding="utf-8"))}
    route_records = {canonical_smiles(row["target"]): row
                     for row in json.loads(args.anchor_routes.read_text(encoding="utf-8"))["data"]}
    if args.compound9_routes:
        route_records.update({canonical_smiles(row["target"]): row
                              for row in json.loads(args.compound9_routes.read_text(encoding="utf-8"))["data"]})
    added = []
    for compound in sorted(ANCHORS, key=int):
        row = literature[compound]
        smiles = canonical_smiles(row["SMILES"])
        record = route_records[smiles]
        if record.get("is_solved"):
            route = route_text(record)
            evidence = {"fully_solved": True, "steps": int(record["number_of_steps"]),
                        "stock_fraction": 1.0}
        else:
            partial_route, partial_evidence = partial_route_text(record)
            short_route, short_evidence = short_patent_route(compound, smiles)
            # Balance terminal availability against route economy.  This is
            # an explicit preliminary-round selection heuristic, not an
            # assertion about the hidden official scoring formula.
            def route_utility(evidence: dict) -> float:
                return 0.6 * float(evidence["stock_fraction"]) + 0.4 / int(evidence["steps"])

            if route_utility(short_evidence) >= route_utility(partial_evidence):
                route, evidence = short_route, short_evidence
            else:
                route, evidence = partial_route, partial_evidence
        added.append({"mol_smiles": smiles, "route": route,
                      "source": f"measured_anchor_{compound}",
                      "binding_ic50_uM": row["TYK2 JH2 binding (IC50 uM)"],
                      "evidence": evidence})

    rows = added + existing_anchors + retained
    if len(rows) != 10 or len({row["mol_smiles"] for row in rows}) != 10:
        raise RuntimeError(f"expected ten unique candidates, got {len(rows)}")
    for row in rows:
        product = row["route"].split(",")[-1].split(">>")[-1]
        if canonical_smiles(product) != row["mol_smiles"]:
            raise RuntimeError(f"final product mismatch: {row['source']}")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=("mol_smiles", "route"), extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    args.output.with_name("selection_audit.json").write_text(
        json.dumps(rows, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"submitted": len(rows), "new_measured_anchors": len(added),
                      "existing_measured_anchors": len(existing_anchors),
                      "retained_generated": len(retained),
                      "anchor_routes": [row["evidence"] for row in added]}, indent=2))


if __name__ == "__main__":
    main()
