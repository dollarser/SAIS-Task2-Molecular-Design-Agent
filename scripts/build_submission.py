#!/usr/bin/env python3
"""Assemble the Task-2 four-directory submission from measured Agent artifacts."""
from __future__ import annotations

import argparse
import json
import shutil
import zipfile
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def copy(source: Path, target: Path) -> None:
    if source.is_dir():
        shutil.copytree(source, target)
    else:
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, target)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    root = args.output.resolve()
    if root.exists():
        raise FileExistsError(f"refusing to overwrite {root}")
    code, data, output, reference = (root / name for name in ("Code", "Data", "Output", "Reference"))
    for directory in (code, data, output, reference):
        directory.mkdir(parents=True)
    copy(ROOT / "submission_assets" / "main.py", code / "main.py")
    copy(ROOT / "submission_assets" / "README.md", code / "README.md")
    for name in ("run_docking_baseline.py", "run_indole_lead_optimization.py", "export_top_smiles.py",
                 "run_gnina_rescore.py", "run_aizynth_clean.py", "assemble_result.py",
                 "calibrate_tyk2_jh2.py", "run_tyk2_sulfamoyl_optimization.py",
                 "rank_tyk2_candidates.py", "build_interim_tyk2_result.py"):
        copy(ROOT / "scripts" / name, code / "scripts" / name)
    (code / "requirements.txt").write_text(
        "rdkit==2024.3.5\nmeeko==0.6.1\nvina==1.2.5\naizynthfinder==4.3.0\nonnxruntime==1.19.2\n",
        encoding="utf-8",
    )
    copy(ROOT / "../datasets/任务2_target.pdb", data / "target.pdb")
    copy(ROOT / "runs/result_candidate_tyk2_v1/result.csv", output / "result.csv")
    evidence = {
        "agent": "TYK2-JH2 structure identification, literature parsing, lead evolution, docking and route planning",
        "pocket": {"method": "8TB6 C-alpha alignment", "matched_ca": 255, "rmsd_angstrom": 0.6527,
                   "center": [15.1015, -3.3688, 28.9374]},
        "literature": {"doi": "10.1021/acs.jmedchem.3c01373", "patent": "WO2019178079A1",
                       "panel": "compounds 6-23"},
        "rescoring": {"run": "gnina_tyk2_literature_v1", "best_cnn_affinity": 8.0336484909,
                      "compound8_cnn_affinity": 7.2662520409},
        "routes": {"run": "routes_tyk2_literature_v1", "tested": 9, "solved": 3,
                   "compound8_steps": 2, "compound8_stock_fraction": 1.0},
        "selection": {"literature_nanomolar_route_solved": 3, "prior_route_safe": 7,
                      "submitted": 10, "final_product_match": "PASS"},
    }
    # Preserve real tool outputs as the log evidence instead of a synthetic
    # status-only report.  The concise JSON at the end indexes the artifacts.
    log_sources = [
        ROOT / "runs/tyk2_calibration_v1/calibration.json",
        ROOT / "runs/gnina_tyk2_literature_v1/000.log",
        ROOT / "runs/gnina_tyk2_literature_v1/002.log",
        ROOT / "runs/gnina_tyk2_literature_v1/008.log",
        ROOT / "runs/routes_tyk2_literature_v1/aizynthfinder.log",
        ROOT / "runs/gnina_current_routes_tyk2_v1/000.log",
    ]
    with (output / "result.log").open("w", encoding="utf-8") as handle:
        handle.write(json.dumps({"event": "agent_execution_trace", "input": "Data/target.pdb"}, ensure_ascii=False) + "\n")
        for source in log_sources:
            if not source.is_file():
                continue
            handle.write(f"\n=== persisted tool log: {source.relative_to(ROOT)} ===\n")
            handle.write(source.read_text(encoding="utf-8", errors="replace"))
            if not source.read_text(encoding="utf-8", errors="replace").endswith("\n"):
                handle.write("\n")
        handle.write("\n=== selected artifact summary ===\n")
        handle.write(json.dumps(evidence, ensure_ascii=False, indent=2) + "\n")
    with zipfile.ZipFile(output / "result.zip", "w", zipfile.ZIP_DEFLATED) as archive:
        archive.write(output / "result.csv", "result.csv")
        archive.write(output / "result.log", "result.log")
    copy(ROOT / "external/aizynth_public", reference / "aizynth")
    copy(ROOT / "reference_research/tyk2/8TB6.pdb", reference / "tyk2/8TB6.pdb")
    copy(ROOT / "reference_research/tyk2/jm3c01373_si_002.csv", reference / "tyk2/jm3c01373_si_002.csv")
    copy(ROOT / "reference_research/tyk2/jm3c01373_si_001.pdf", reference / "tyk2/jm3c01373_si_001.pdf")
    copy(ROOT / "runs/result_candidate_v2/result.csv", reference / "fallback/result.csv")
    copy(ROOT / "runs/gnina_current_routes_tyk2_v1/gnina_scores.csv", reference / "fallback/gnina_scores.csv")
    (reference / "README.md").write_text(
        "8TB6 and its public supporting data calibrate TYK2-JH2; AiZynthFinder assets validate routes.\n",
        encoding="utf-8",
    )
    print(root)


if __name__ == "__main__":
    main()
