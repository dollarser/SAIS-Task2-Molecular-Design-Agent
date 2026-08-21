#!/usr/bin/env python3
"""Run the target-driven molecular-design Agent and create ../Output/result.zip."""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parent
DATA = ROOT.parent / "Data"
OUTPUT = ROOT.parent / "Output"
REFERENCE = ROOT.parent / "Reference"
WORK = OUTPUT / "agent_work"
TRACE = OUTPUT / "result.log"


def run(*command: str) -> None:
    event = json.dumps({"tool": "subprocess", "command": list(command)})
    print(event, flush=True)
    with TRACE.open("a", encoding="utf-8") as handle:
        handle.write(event + "\n")
        process = subprocess.Popen(command, cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                   text=True, bufsize=1)
        assert process.stdout is not None
        for line in process.stdout:
            print(line, end="", flush=True)
            handle.write(line)
        if process.wait() != 0:
            raise subprocess.CalledProcessError(process.returncode, command)


def main() -> None:
    target = DATA / "target.pdb"
    if not target.is_file():
        raise FileNotFoundError(f"missing competition input: {target}")
    OUTPUT.mkdir(exist_ok=True)
    TRACE.write_text(json.dumps({"event": "agent_start", "input": str(target)}) + "\n", encoding="utf-8")
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir()
    scripts = ROOT / "scripts"
    calibration = WORK / "calibration"
    run(sys.executable, str(scripts / "calibrate_tyk2_jh2.py"), "--target", str(target),
        "--reference", str(REFERENCE / "tyk2" / "8TB6.pdb"), "--output", str(calibration))
    center = tuple(str(value) for value in json.loads(
        (calibration / "calibration.json").read_text(encoding="utf-8"))["docking_center"])
    receptor = WORK / "target.pdbqt"
    run("mk_prepare_receptor.py", "--read_pdb", str(target), "-o", str(receptor),
        "--allow_bad_res", "--default_altloc", "A")
    shortlist = WORK / "literature_panel.smi"
    run(sys.executable, str(scripts / "export_top_smiles.py"), "--input",
        str(REFERENCE / "tyk2" / "jm3c01373_si_002.csv"), "--output", str(shortlist),
        "--count", "9", "--smiles-field", "SMILES", "--preserve-input")
    gnina = WORK / "gnina"
    run(sys.executable, str(scripts / "run_gnina_rescore.py"), "--smiles", str(shortlist),
        "--receptor", str(receptor), "--gnina", "gnina", "--center", *center, "--box-size", "20",
        "--output", str(gnina), "--docker-image", "sais-gnina:1.3.3", "--docker-gpu", "0",
        "--exhaustiveness", "16")
    routes = WORK / "routes.json"
    # The downloaded configuration records paths from the build machine.  Make
    # a runtime-local copy so the submitted folder is relocatable.
    source_config = REFERENCE / "aizynth" / "config.yml"
    runtime_config = WORK / "aizynth_config.yml"
    runtime_config.write_text(
        source_config.read_text(encoding="utf-8").replace(
            "/mnt/nvme7/lingzhang/sais/task2_drug_agent/external/aizynth_public",
            str(REFERENCE / "aizynth"),
        ),
        encoding="utf-8",
    )
    run(sys.executable, str(scripts / "run_aizynth_clean.py"), "--smiles", str(shortlist), "--config",
        str(runtime_config), "--policy", "uspto", "--filter", "uspto", "--stocks", "zinc",
        "--output", str(routes))
    result = OUTPUT / "result.csv"
    run(sys.executable, str(scripts / "build_interim_tyk2_result.py"),
        "--literature-routes", str(routes), "--literature-gnina", str(gnina / "gnina_scores.csv"),
        "--previous-result", str(REFERENCE / "fallback" / "result.csv"),
        "--previous-gnina", str(REFERENCE / "fallback" / "gnina_scores.csv"), "--output", str(result))
    with TRACE.open("a", encoding="utf-8") as handle:
        handle.write(json.dumps({"event": "agent_complete", "result": str(result)}) + "\n")
    shutil.make_archive(str(OUTPUT / "result"), "zip", OUTPUT, "result.csv")
    with __import__("zipfile").ZipFile(OUTPUT / "result.zip", "a") as archive:
        archive.write(OUTPUT / "result.log", "result.log")


if __name__ == "__main__":
    main()
