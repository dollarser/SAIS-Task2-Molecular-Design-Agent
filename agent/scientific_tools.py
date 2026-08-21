#!/usr/bin/env python3
"""Generic local and scientific tools for the lightweight agent."""
from __future__ import annotations

import csv
import html
import json
import os
import re
import shlex
import signal
import subprocess
import tempfile
import uuid
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, TYPE_CHECKING
from urllib.parse import parse_qs, quote_plus, unquote, urlparse

import httpx
from rdkit import Chem

if TYPE_CHECKING:
    from lightweight_agent import DurableSession


MAX_TOOL_OUTPUT = 30_000


def schema(name: str, description: str, properties: dict[str, Any] | None = None,
           required: list[str] | None = None) -> dict[str, Any]:
    return {
        "type": "function",
        "function": {
            "name": name,
            "description": description,
            "parameters": {
                "type": "object",
                "properties": properties or {},
                "required": required or [],
                "additionalProperties": False,
            },
        },
    }


class ScientificTools:
    def __init__(self, repository: Path, workspace: Path, session: "DurableSession",
                 additional_read_roots: list[Path] | None = None):
        self.repository = repository.resolve()
        self.workspace = workspace.resolve()
        self.read_roots = [self.repository, self.workspace]
        for root in additional_read_roots or []:
            resolved = root.resolve()
            if not resolved.exists():
                raise FileNotFoundError(f"configured read root does not exist: {resolved}")
            self.read_roots.append(resolved)
        self.processes: dict[str, subprocess.Popen[bytes]] = {}
        self.session = session
        self.finished: dict[str, Any] | None = None
        self.schemas = self._schemas()
        self.handlers = {
            "list_files": self.list_files,
            "read_file": self.read_file,
            "search_text": self.search_text,
            "write_file": self.write_file,
            "replace_in_file": self.replace_in_file,
            "run_bash": self.run_bash,
            "start_job": self.start_job,
            "check_job": self.check_job,
            "stop_job": self.stop_job,
            "gpu_status": self.gpu_status,
            "web_search": self.web_search,
            "fetch_url": self.fetch_url,
            "validate_result_csv": self.validate_result_csv,
            "validate_submission_zip": self.validate_submission_zip,
            "finish": self.finish,
        }

    def _schemas(self) -> list[dict[str, Any]]:
        path = {"path": {"type": "string", "description": "Path relative to repository root"}}
        return [
            schema("list_files", "List repository files with rg --files.", {
                "path": {"type": "string", "default": "."},
                "glob": {"type": "string", "description": "Optional rg glob"},
                "limit": {"type": "integer", "default": 200},
                "include_ignored": {"type": "boolean", "default": False},
            }),
            schema("read_file", "Read a UTF-8 text file or extract text from a local PDF.", {
                **path,
                "start_line": {"type": "integer", "default": 1},
                "end_line": {"type": "integer", "description": "Inclusive; omit for bounded remainder"},
            }, ["path"]),
            schema("search_text", "Search repository text with ripgrep.", {
                "query": {"type": "string"},
                "path": {"type": "string", "default": "."},
                "glob": {"type": "string"},
                "limit": {"type": "integer", "default": 100},
                "include_ignored": {"type": "boolean", "default": False},
            }, ["query"]),
            schema("write_file", "Create or replace a UTF-8 text file inside the repository or run workspace.", {
                **path, "content": {"type": "string"},
            }, ["path", "content"]),
            schema("replace_in_file", "Make one exact, auditable replacement in a text file.", {
                **path, "old": {"type": "string"}, "new": {"type": "string"},
                "expected_count": {"type": "integer", "default": 1},
            }, ["path", "old", "new"]),
            schema("run_bash", "Run a foreground Bash command for bounded inspection, tests, or short experiments.", {
                "command": {"type": "string"},
                "workdir": {"type": "string", "default": "."},
                "timeout_seconds": {"type": "integer", "default": 60},
                "env": {"type": "object", "additionalProperties": {"type": "string"}},
            }, ["command"]),
            schema("start_job", "Launch a long experiment in its own process group and persist PID, command, log, and exit status.", {
                "command": {"type": "string"},
                "workdir": {"type": "string", "default": "."},
                "name": {"type": "string"},
                "env": {"type": "object", "additionalProperties": {"type": "string"}},
            }, ["command", "name"]),
            schema("check_job", "Read one background job's durable status and bounded log tail.", {
                "job_id": {"type": "string"}, "tail_lines": {"type": "integer", "default": 80},
            }, ["job_id"]),
            schema("stop_job", "Terminate one Agent-owned background process group.", {
                "job_id": {"type": "string"},
            }, ["job_id"]),
            schema("gpu_status", "Read GPU utilization, memory, and active compute processes with nvidia-smi."),
            schema("web_search", "Search the public web and return result titles, URLs, and snippets.", {
                "query": {"type": "string"}, "limit": {"type": "integer", "default": 8},
            }, ["query"]),
            schema("fetch_url", "Fetch a public HTML/text/PDF URL and return bounded extracted text.", {
                "url": {"type": "string"}, "max_chars": {"type": "integer", "default": 20000},
            }, ["url"]),
            schema("validate_result_csv", "Validate Task-2 SMILES, reactions, uniqueness, route continuity, and terminal products.", path, ["path"]),
            schema("validate_submission_zip", "Validate that a Task-2 ZIP contains only root result.csv and result.log, then validate CSV.", path, ["path"]),
            schema("finish", "Finish the research loop with evidence and artifact paths.", {
                "status": {"type": "string", "enum": ["success", "blocked"]},
                "summary": {"type": "string"},
                "artifacts": {"type": "array", "items": {"type": "string"}},
                "evidence": {"type": "array", "items": {"type": "string"}},
                "next_step": {"type": "string"},
            }, ["status", "summary", "artifacts", "evidence"]),
        ]

    def resolve(self, raw: str, *, write: bool = False) -> Path:
        candidate = Path(raw)
        if not candidate.is_absolute():
            candidate = self.repository / candidate
        candidate = candidate.resolve()
        roots = [self.repository, self.workspace] if write else self.read_roots
        if not any(candidate == root or root in candidate.parents for root in roots):
            raise ValueError(f"path outside allowed roots: {candidate}")
        return candidate

    def execute(self, name: str, arguments: dict[str, Any]) -> str:
        if name not in self.handlers:
            raise ValueError(f"unknown tool: {name}")
        redacted = {
            key: ("<redacted>" if re.search(r"key|token|secret|password|credential", key, re.I) else value)
            for key, value in arguments.items()
        }
        if isinstance(redacted.get("env"), dict):
            redacted["env"] = {
                key: ("<redacted>" if re.search(r"key|token|secret|password|credential", key, re.I) else value)
                for key, value in redacted["env"].items()
            }
        self.session.event("tool_call", tool=name, arguments=redacted)
        result = str(self.handlers[name](arguments))
        result = result if len(result) <= MAX_TOOL_OUTPUT else result[:MAX_TOOL_OUTPUT] + "\n...[truncated]"
        self.session.event("tool_result", tool=name, result=result)
        return result

    def list_files(self, arguments: dict[str, Any]) -> str:
        root = self.resolve(str(arguments.get("path", ".")))
        limit = max(1, min(int(arguments.get("limit", 200)), 2000))
        command = ["rg", "--files"]
        if arguments.get("include_ignored"):
            command.extend(["--hidden", "--no-ignore"])
        if arguments.get("glob"):
            command.extend(["-g", str(arguments["glob"])])
        result = subprocess.run(command, cwd=root, text=True, capture_output=True, timeout=30)
        lines = result.stdout.splitlines()[:limit]
        return "\n".join(lines) or result.stderr.strip() or "no files"

    def read_file(self, arguments: dict[str, Any]) -> str:
        path = self.resolve(arguments["path"])
        if not path.is_file():
            raise FileNotFoundError(path)
        if path.suffix.lower() == ".pdf":
            result = subprocess.run(["pdftotext", str(path), "-"], text=True, capture_output=True, timeout=60)
            if result.returncode:
                raise RuntimeError(result.stderr.strip())
            text = result.stdout
        else:
            text = path.read_text(encoding="utf-8", errors="replace")
        lines = text.splitlines()
        start = max(1, int(arguments.get("start_line", 1)))
        end = min(len(lines), int(arguments.get("end_line", start + 499)))
        return "\n".join(f"{number:6d}\t{lines[number - 1]}" for number in range(start, end + 1))

    def search_text(self, arguments: dict[str, Any]) -> str:
        root = self.resolve(str(arguments.get("path", ".")))
        limit = max(1, min(int(arguments.get("limit", 100)), 1000))
        command = ["rg", "-n", "--max-count", str(limit)]
        if arguments.get("include_ignored"):
            command.extend(["--hidden", "--no-ignore"])
        if arguments.get("glob"):
            command.extend(["-g", str(arguments["glob"])])
        command.extend(["--", arguments["query"], "."])
        result = subprocess.run(command, cwd=root, text=True, capture_output=True, timeout=30)
        return (result.stdout or result.stderr or "no matches")[:MAX_TOOL_OUTPUT]

    def write_file(self, arguments: dict[str, Any]) -> str:
        path = self.resolve(arguments["path"], write=True)
        path.parent.mkdir(parents=True, exist_ok=True)
        content = arguments["content"]
        temporary = path.with_suffix(path.suffix + ".agent-tmp")
        temporary.write_text(content, encoding="utf-8")
        temporary.replace(path)
        return f"wrote {path} ({len(content.encode('utf-8'))} bytes)"

    def replace_in_file(self, arguments: dict[str, Any]) -> str:
        path = self.resolve(arguments["path"], write=True)
        text = path.read_text(encoding="utf-8")
        expected = int(arguments.get("expected_count", 1))
        observed = text.count(arguments["old"])
        if observed != expected:
            raise ValueError(f"expected {expected} matches, found {observed}")
        updated = text.replace(arguments["old"], arguments["new"])
        temporary = path.with_suffix(path.suffix + ".agent-tmp")
        temporary.write_text(updated, encoding="utf-8")
        temporary.replace(path)
        return f"updated {path}; replacements={observed}"

    @staticmethod
    def command_preflight(command: str) -> None:
        forbidden = [
            r"\brm\s+[^\n]*(?:-rf|-fr)\b",
            r"\bgit\s+reset\s+--hard\b",
            r"\bgit\s+clean\s+-[^\n]*f",
            r"\b(?:sudo|shutdown|reboot|poweroff|mkfs)\b",
            r"\bdd\s+if=",
            r"\bkill\s+-9\s+-1\b",
            r":\(\)\s*\{",
        ]
        for pattern in forbidden:
            if re.search(pattern, command):
                raise ValueError(f"command rejected by preflight rule: {pattern}")

    def command_context(self, arguments: dict[str, Any]) -> tuple[str, Path, dict[str, str]]:
        command = str(arguments["command"])
        self.command_preflight(command)
        workdir = self.resolve(str(arguments.get("workdir", ".")), write=True)
        if not workdir.is_dir():
            raise NotADirectoryError(workdir)
        environment = {
            key: value
            for key, value in os.environ.items()
            if not re.search(r"key|token|secret|password|credential", key, re.I)
        }
        for key, value in (arguments.get("env") or {}).items():
            if not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", key):
                raise ValueError(f"invalid environment key: {key}")
            if re.search(r"key|token|secret|password|credential", key, re.I):
                raise ValueError(f"sensitive environment keys are not passed to tool subprocesses: {key}")
            environment[str(key)] = str(value)
        return command, workdir, environment

    def run_bash(self, arguments: dict[str, Any]) -> str:
        command, workdir, environment = self.command_context(arguments)
        timeout = max(1, min(int(arguments.get("timeout_seconds", 60)), 3600))
        result = subprocess.run(
            ["/bin/bash", "-lc", command], cwd=workdir, env=environment,
            text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=timeout,
        )
        return f"exit_code={result.returncode}\n{result.stdout}"

    def start_job(self, arguments: dict[str, Any]) -> str:
        command, workdir, environment = self.command_context(arguments)
        job_id = f"{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S')}-{uuid.uuid4().hex[:8]}"
        job_root = self.workspace / "jobs" / job_id
        job_root.mkdir(parents=True)
        log_path = job_root / "job.log"
        exit_path = job_root / "exit_code"
        runner_path = job_root / "runner.sh"
        runner_path.write_text(
            "#!/bin/bash\nset +e\n(\n" + command + "\n)\njob_code=$?\nprintf '%s\\n' \"$job_code\" > "
            + shlex.quote(str(exit_path)) + "\nexit \"$job_code\"\n",
            encoding="utf-8",
        )
        runner_path.chmod(0o700)
        log_handle = log_path.open("ab", buffering=0)
        process = subprocess.Popen(
            ["/bin/bash", str(runner_path)], cwd=workdir, env=environment,
            stdout=log_handle, stderr=subprocess.STDOUT, start_new_session=True,
        )
        self.processes[job_id] = process
        log_handle.close()
        metadata = {
            "job_id": job_id, "name": arguments["name"], "pid": process.pid,
            "command": command, "workdir": str(workdir), "started_at": datetime.now(timezone.utc).isoformat(),
            "log": str(log_path), "exit_code_file": str(exit_path),
        }
        (job_root / "job.json").write_text(json.dumps(metadata, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        return json.dumps({**metadata, "status": "running"}, ensure_ascii=False, indent=2)

    def job_metadata(self, job_id: str) -> tuple[Path, dict[str, Any]]:
        if not re.fullmatch(r"[A-Za-z0-9_-]+", job_id):
            raise ValueError("invalid job id")
        root = self.workspace / "jobs" / job_id
        path = root / "job.json"
        if not path.is_file():
            raise FileNotFoundError(path)
        return root, json.loads(path.read_text(encoding="utf-8"))

    def check_job(self, arguments: dict[str, Any]) -> str:
        root, metadata = self.job_metadata(arguments["job_id"])
        exit_path = root / "exit_code"
        if exit_path.is_file():
            exit_code = int(exit_path.read_text(encoding="utf-8").strip())
            status = "completed" if exit_code == 0 else "failed"
            process = self.processes.pop(arguments["job_id"], None)
            if process is not None:
                process.wait(timeout=1)
        else:
            try:
                os.kill(int(metadata["pid"]), 0)
                status, exit_code = "running", None
            except ProcessLookupError:
                status, exit_code = "lost", None
        tail_lines = max(1, min(int(arguments.get("tail_lines", 80)), 500))
        log_path = root / "job.log"
        lines = log_path.read_text(encoding="utf-8", errors="replace").splitlines() if log_path.is_file() else []
        return json.dumps({
            **metadata, "status": status, "exit_code": exit_code,
            "log_tail": "\n".join(lines[-tail_lines:]),
        }, ensure_ascii=False, indent=2)

    def stop_job(self, arguments: dict[str, Any]) -> str:
        root, metadata = self.job_metadata(arguments["job_id"])
        if (root / "exit_code").is_file():
            return "job already terminal"
        try:
            os.killpg(int(metadata["pid"]), signal.SIGTERM)
        except ProcessLookupError:
            return "job process is already absent"
        return f"sent SIGTERM to Agent-owned process group {metadata['pid']}"

    def gpu_status(self, _: dict[str, Any]) -> str:
        query = "index,name,utilization.gpu,memory.used,memory.total,temperature.gpu"
        summary = subprocess.run(
            ["nvidia-smi", f"--query-gpu={query}", "--format=csv,noheader,nounits"],
            text=True, capture_output=True, timeout=20,
        )
        processes = subprocess.run(
            ["nvidia-smi", "--query-compute-apps=gpu_uuid,pid,process_name,used_memory", "--format=csv,noheader"],
            text=True, capture_output=True, timeout=20,
        )
        return f"GPUs:\n{summary.stdout}\nProcesses:\n{processes.stdout or 'none'}"

    def web_search(self, arguments: dict[str, Any]) -> str:
        limit = max(1, min(int(arguments.get("limit", 8)), 20))
        url = "https://html.duckduckgo.com/html/?q=" + quote_plus(arguments["query"])
        response = httpx.get(url, headers={"User-Agent": "Mozilla/5.0 SAIS-Research-Agent"}, timeout=30, follow_redirects=True)
        response.raise_for_status()
        pattern = re.compile(r'<a[^>]+class="result__a"[^>]+href="([^"]+)"[^>]*>(.*?)</a>', re.I | re.S)
        results = []
        for target, title in pattern.findall(response.text):
            parsed = urlparse(html.unescape(target))
            if parsed.netloc.endswith("duckduckgo.com") and "uddg" in parse_qs(parsed.query):
                target = unquote(parse_qs(parsed.query)["uddg"][0])
            clean_title = re.sub(r"<[^>]+>", "", html.unescape(title)).strip()
            results.append({"title": clean_title, "url": target})
            if len(results) == limit:
                break
        return json.dumps(results, ensure_ascii=False, indent=2) if results else "no parsed search results"

    def fetch_url(self, arguments: dict[str, Any]) -> str:
        url = arguments["url"]
        if urlparse(url).scheme not in {"http", "https"}:
            raise ValueError("only http/https URLs are allowed")
        maximum = max(1000, min(int(arguments.get("max_chars", 20000)), MAX_TOOL_OUTPUT))
        response = httpx.get(url, headers={"User-Agent": "Mozilla/5.0 SAIS-Research-Agent"}, timeout=60, follow_redirects=True)
        response.raise_for_status()
        content_type = response.headers.get("content-type", "").lower()
        if "pdf" in content_type or urlparse(str(response.url)).path.lower().endswith(".pdf"):
            with tempfile.TemporaryDirectory(dir=self.workspace) as temporary:
                pdf = Path(temporary) / "source.pdf"
                pdf.write_bytes(response.content[:20_000_000])
                result = subprocess.run(["pdftotext", str(pdf), "-"], text=True, capture_output=True, timeout=90)
                if result.returncode:
                    raise RuntimeError(result.stderr.strip())
                return result.stdout[:maximum]
        text = response.text
        text = re.sub(r"(?is)<(script|style).*?>.*?</\1>", " ", text)
        text = re.sub(r"(?s)<[^>]+>", " ", text)
        text = re.sub(r"\s+", " ", html.unescape(text)).strip()
        return text[:maximum]

    @staticmethod
    def canonical(smiles: str) -> str:
        molecule = Chem.MolFromSmiles(smiles)
        if molecule is None:
            raise ValueError(f"invalid SMILES: {smiles}")
        for atom in molecule.GetAtoms():
            atom.SetAtomMapNum(0)
        return Chem.MolToSmiles(molecule, canonical=True, isomericSmiles=True)

    def validate_rows(self, rows: list[dict[str, str]]) -> dict[str, Any]:
        errors: list[str] = []
        molecules: list[str] = []
        reaction_count = 0
        for row_index, row in enumerate(rows, 1):
            try:
                molecule = self.canonical(row.get("mol_smiles", ""))
                molecules.append(molecule)
            except ValueError as error:
                errors.append(f"row {row_index}: {error}")
                continue
            steps = [item.strip() for item in row.get("route", "").split(",") if item.strip()]
            if not steps:
                errors.append(f"row {row_index}: empty route")
                continue
            parsed_steps: list[tuple[set[str], str]] = []
            for step_index, step in enumerate(steps, 1):
                if step.count(">>") != 1:
                    errors.append(f"row {row_index} step {step_index}: expected one >>")
                    continue
                left, right = step.split(">>")
                try:
                    reactants = {self.canonical(item) for item in left.split(".") if item}
                    product = self.canonical(right)
                except ValueError as error:
                    errors.append(f"row {row_index} step {step_index}: {error}")
                    continue
                parsed_steps.append((reactants, product))
                reaction_count += 1
            # Convergent routes may build two branches independently.  Require
            # every non-terminal intermediate to be consumed later rather than
            # requiring each line to consume the immediately preceding branch.
            for step_index, (_, product) in enumerate(parsed_steps[:-1], 1):
                later_reactants = set().union(*(item[0] for item in parsed_steps[step_index:]))
                if product not in later_reactants:
                    errors.append(f"row {row_index} step {step_index}: intermediate is never consumed later")
            try:
                terminal = self.canonical(steps[-1].split(">>")[-1])
                if terminal != molecule:
                    errors.append(f"row {row_index}: terminal product mismatch")
            except ValueError:
                pass
        duplicates = len(molecules) - len(set(molecules))
        if duplicates:
            errors.append(f"duplicate canonical molecules: {duplicates}")
        return {
            "passed": not errors,
            "rows": len(rows),
            "unique_molecules": len(set(molecules)),
            "reaction_count": reaction_count,
            "errors": errors,
        }

    def validate_result_csv(self, arguments: dict[str, Any]) -> str:
        path = self.resolve(arguments["path"])
        with path.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            if reader.fieldnames != ["mol_smiles", "route"]:
                raise ValueError(f"unexpected CSV fields: {reader.fieldnames}")
            result = self.validate_rows(list(reader))
        result["path"] = str(path)
        return json.dumps(result, ensure_ascii=False, indent=2)

    def validate_submission_zip(self, arguments: dict[str, Any]) -> str:
        path = self.resolve(arguments["path"])
        with zipfile.ZipFile(path) as archive:
            names = sorted(archive.namelist())
            if names != ["result.csv", "result.log"]:
                raise ValueError(f"unexpected ZIP members: {names}")
            rows = list(csv.DictReader(archive.read("result.csv").decode("utf-8").splitlines()))
            result = self.validate_rows(rows)
            log_bytes = len(archive.read("result.log"))
            if log_bytes == 0:
                result["passed"] = False
                result["errors"].append("result.log is empty")
            result.update({"path": str(path), "members": names, "result_log_bytes": log_bytes})
        return json.dumps(result, ensure_ascii=False, indent=2)

    def finish(self, arguments: dict[str, Any]) -> str:
        artifacts = []
        missing = []
        for item in arguments.get("artifacts", []):
            try:
                path = self.resolve(item, write=True)
                artifacts.append(str(path))
                if not path.exists():
                    missing.append(str(path))
            except ValueError:
                missing.append(item)
        if arguments["status"] == "success" and missing:
            raise ValueError(f"success artifacts do not exist: {missing}")
        self.finished = {
            "status": arguments["status"],
            "summary": arguments["summary"],
            "artifacts": artifacts,
            "evidence": arguments["evidence"],
            "next_step": arguments.get("next_step", ""),
            "finished_at": datetime.now(timezone.utc).isoformat(),
        }
        return json.dumps(self.finished, ensure_ascii=False, indent=2)
