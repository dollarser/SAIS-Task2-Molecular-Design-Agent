#!/usr/bin/env python3
"""Run a small auditable Task-2 research agent through the organiser proxy."""
from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
from pathlib import Path
from urllib.parse import quote_plus
from urllib.request import Request, urlopen

import httpx


ROOT = Path(__file__).resolve().parents[1]


def function(name: str, description: str, properties: dict | None = None,
             required: list[str] | None = None) -> dict:
    return {
        "type": "function",
        "function": {
            "name": name,
            "description": description,
            "parameters": {
                "type": "object",
                "properties": properties or {},
                "required": required or [],
            },
        },
    }


TOOLS = [
    function("read_evidence", "Read the preliminary-round rules, strategy note, literature table, and candidate audit."),
    function(
        "search_project",
        "Search local scientific notes, source, and experiment evidence with a literal query.",
        {"query": {"type": "string"}},
        ["query"],
    ),
    function(
        "web_search",
        "Search the public web for a paper, patent, protein structure, or method reference.",
        {"query": {"type": "string"}},
        ["query"],
    ),
    function("inspect_candidates", "Inspect the fixed candidate CSV and measured selection audit."),
    function("validate_result", "Validate molecule SMILES, reaction SMILES, uniqueness, and final-product consistency."),
    function(
        "write_note",
        "Write an Agent-authored research or decision note in this run workspace.",
        {"path": {"type": "string"}, "content": {"type": "string"}},
        ["path", "content"],
    ),
]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--csv", type=Path, required=True)
    parser.add_argument("--url", default="http://127.0.0.1:8082/v1/chat/completions")
    parser.add_argument("--model", default=os.environ.get("DEEPSEEK_MODEL", "deepseek-v4-flash"))
    args = parser.parse_args()
    workspace = args.workspace.resolve()
    candidate_csv = args.csv.resolve()
    workspace.mkdir(parents=True, exist_ok=True)
    if not candidate_csv.is_file():
        raise FileNotFoundError(candidate_csv)

    called: list[str] = []

    def read_evidence(_: dict) -> str:
        rules = subprocess.run(
            ["pdftotext", str(ROOT.parent / "competition/世界科学智能大赛 赛题2.pdf"), "-"],
            text=True,
            capture_output=True,
            timeout=30,
            check=True,
        ).stdout
        sections = [
            "## Official preliminary rules\n" + rules[3500:8500],
            "## Strategy\n" + (ROOT / "docs/preliminary_score_optimization.md").read_text(encoding="utf-8")[:8000],
            "## Literature activity table\n" + (ROOT / "reference_research/tyk2/jm3c01373_si_002.csv").read_text(encoding="utf-8")[:8000],
            "## Selection audit\n" + (ROOT / "runs/result_candidate_tyk2_v2/selection_audit.json").read_text(encoding="utf-8")[:10000],
        ]
        return "\n\n".join(sections)

    def search_project(arguments: dict) -> str:
        query = arguments["query"]
        result = subprocess.run(
            ["rg", "-n", "--max-count", "30", "--glob", "!submissions/**", "--", query, "."],
            cwd=ROOT,
            text=True,
            capture_output=True,
            timeout=30,
        )
        return (result.stdout + result.stderr)[:10000] or "no local matches"

    def web_search(arguments: dict) -> str:
        url = "https://html.duckduckgo.com/html/?q=" + quote_plus(arguments["query"])
        request = Request(url, headers={"User-Agent": "SAIS-Task2-Agent/1.0"})
        with urlopen(request, timeout=30) as response:
            return response.read(30000).decode("utf-8", errors="replace")[:10000]

    def inspect_candidates(_: dict) -> str:
        rows = list(csv.DictReader(candidate_csv.open(encoding="utf-8")))
        audit_path = ROOT / "runs/result_candidate_tyk2_v2/selection_audit.json"
        audit = json.loads(audit_path.read_text(encoding="utf-8"))
        return json.dumps(
            {
                "candidate_csv": str(candidate_csv.relative_to(ROOT)),
                "rows": len(rows),
                "unique_smiles": len({row["mol_smiles"] for row in rows}),
                "route_steps": [len(row["route"].split(",")) for row in rows],
                "selection_audit": audit,
                "controlled_score_observation": {
                    "previous": 0.494127,
                    "current": 0.497749,
                    "delta": 0.003622,
                    "only_result_csv_changed": True,
                },
            },
            ensure_ascii=False,
            indent=2,
        )[:14000]

    def validate_result(_: dict) -> str:
        validator = r'''
import csv, json, sys
from rdkit import Chem
rows=list(csv.DictReader(open(sys.argv[1], encoding="utf-8")))
errors=[]; canonical=[]
for i,row in enumerate(rows):
    mol=Chem.MolFromSmiles(row.get("mol_smiles", ""))
    if mol is None:
        errors.append(f"row {i}: invalid molecule"); continue
    canonical.append(Chem.MolToSmiles(mol, True))
    steps=row.get("route", "").split(",")
    for j,step in enumerate(steps):
        if step.count(">>") != 1:
            errors.append(f"row {i} step {j}: separator"); continue
        left,right=step.split(">>")
        if not left or not right or any(Chem.MolFromSmiles(x) is None for x in left.split(".")) or Chem.MolFromSmiles(right) is None:
            errors.append(f"row {i} step {j}: invalid reaction smiles")
    if steps and ">>" in steps[-1]:
        product=Chem.MolFromSmiles(steps[-1].split(">>")[-1])
        if product is None or Chem.MolToSmiles(product, True) != canonical[-1]:
            errors.append(f"row {i}: final product mismatch")
print(json.dumps({"passed": not errors and len(rows)==10 and len(set(canonical))==10,
                  "rows":len(rows), "unique":len(set(canonical)), "errors":errors}, ensure_ascii=False))
'''
        result = subprocess.run(
            [str(ROOT / ".venv_retro/bin/python"), "-c", validator, str(candidate_csv)],
            text=True,
            capture_output=True,
            timeout=60,
        )
        return result.stdout.strip() + ("\n" + result.stderr.strip() if result.stderr else "") + f"\nexit={result.returncode}"

    def write_note(arguments: dict) -> str:
        path = (workspace / arguments["path"]).resolve()
        if path != workspace and workspace not in path.parents:
            raise ValueError("write outside run workspace")
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(arguments["content"], encoding="utf-8")
        return f"wrote {path.relative_to(workspace)}"

    actions = {
        "read_evidence": read_evidence,
        "search_project": search_project,
        "web_search": web_search,
        "inspect_candidates": inspect_candidates,
        "validate_result": validate_result,
        "write_note": write_note,
    }
    messages = [
        {
            "role": "system",
            "content": (
                "You are an autonomous scientific drug-design Agent for the preliminary round. "
                "Use tools to read evidence, diagnose the score bottleneck, inspect and validate the candidate set, "
                "and write an evidence-based decision note. Distinguish measured results from hypotheses."
            ),
        },
        {
            "role": "user",
            "content": (
                "Investigate the current TYK2-JH2 submission. Read the official rules and local evidence, inspect the "
                "fixed result.csv, relate the controlled leaderboard change 0.494127 to 0.497749 to the method, search "
                "scientific sources if useful, validate the CSV, then write decision.md with diagnosis, rejected strategy, "
                "next hypothesis, and observed validation. Finish with a concise final response."
            ),
        },
    ]
    headers = {"Authorization": f"Bearer {os.environ['DEEPSEEK_API_KEY']}", "Content-Type": "application/json"}
    with httpx.Client(timeout=180) as client:
        for _ in range(20):
            response = client.post(
                args.url,
                headers=headers,
                json={
                    "model": args.model,
                    "messages": messages,
                    "tools": TOOLS,
                    "tool_choice": "auto",
                    "temperature": 0.2,
                    "stream": False,
                    "max_tokens": 5000,
                },
            )
            response.raise_for_status()
            message = response.json()["choices"][0]["message"]
            messages.append(message)
            calls = message.get("tool_calls") or []
            if not calls:
                if {"read_evidence", "inspect_candidates", "validate_result", "write_note"}.issubset(called):
                    print(message.get("content", ""))
                    break
                messages.append({"role": "user", "content": "Continue: required evidence, inspection, validation, and decision note are not all complete."})
                continue
            for call in calls:
                name = call["function"]["name"]
                try:
                    outcome = actions[name](json.loads(call["function"].get("arguments") or "{}"))
                except Exception as exc:
                    outcome = f"TOOL_ERROR {type(exc).__name__}: {exc}"
                called.append(name)
                messages.append({"role": "tool", "tool_call_id": call["id"], "content": outcome})
        else:
            raise RuntimeError("agent exhausted turn budget")
    (workspace / "agent_summary.json").write_text(
        json.dumps({"called_tools": called, "complete": (workspace / "decision.md").is_file()}, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
