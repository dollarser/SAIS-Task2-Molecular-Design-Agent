from __future__ import annotations

import csv
import json
import time
import tempfile
import unittest
import zipfile
from pathlib import Path

import sys

AGENT_DIR = Path(__file__).resolve().parents[1] / "agent"
sys.path.insert(0, str(AGENT_DIR))

from lightweight_agent import DurableSession, compact_messages  # noqa: E402
from scientific_tools import ScientificTools  # noqa: E402


class ToolTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name) / "repo"
        self.workspace = self.root / "runs" / "agent"
        self.root.mkdir()
        self.tools = ScientificTools(self.root, self.workspace, DurableSession(self.workspace))

    def tearDown(self) -> None:
        self.temporary.cleanup()

    def test_path_guard_and_file_edit(self) -> None:
        with self.assertRaises(ValueError):
            self.tools.resolve("/etc/passwd")
        self.tools.execute("write_file", {"path": "notes/a.md", "content": "old\n"})
        self.tools.execute("replace_in_file", {
            "path": "notes/a.md", "old": "old", "new": "new", "expected_count": 1,
        })
        self.assertEqual((self.root / "notes/a.md").read_text(), "new\n")

    def test_additional_root_is_read_only(self) -> None:
        reference = Path(self.temporary.name) / "reference"
        reference.mkdir()
        (reference / "paper.txt").write_text("evidence", encoding="utf-8")
        tools = ScientificTools(
            self.root, self.workspace, DurableSession(self.workspace), [reference]
        )
        self.assertEqual(tools.resolve(str(reference / "paper.txt")), reference / "paper.txt")
        with self.assertRaises(ValueError):
            tools.resolve(str(reference / "new.txt"), write=True)

    def test_command_preflight_and_run(self) -> None:
        with self.assertRaises(ValueError):
            self.tools.execute("run_bash", {"command": "rm -rf output"})
        result = self.tools.execute("run_bash", {"command": "printf 'ok'"})
        self.assertIn("exit_code=0", result)
        self.assertIn("ok", result)
        with self.assertRaises(ValueError):
            self.tools.execute("run_bash", {
                "command": "true", "env": {"PRIVATE_TOKEN": "must-not-leak"},
            })

    def test_result_and_zip_validation(self) -> None:
        csv_path = self.root / "result.csv"
        with csv_path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=["mol_smiles", "route"])
            writer.writeheader()
            writer.writerow({"mol_smiles": "CCO", "route": "CC.O>>CCO"})
        result = json.loads(self.tools.execute("validate_result_csv", {"path": "result.csv"}))
        self.assertTrue(result["passed"])
        zip_path = self.root / "result.zip"
        with zipfile.ZipFile(zip_path, "w") as archive:
            archive.write(csv_path, "result.csv")
            archive.writestr("result.log", "real event log\n")
        result = json.loads(self.tools.execute("validate_submission_zip", {"path": "result.zip"}))
        self.assertTrue(result["passed"])

    def test_convergent_route_is_valid(self) -> None:
        rows = [{
            "mol_smiles": "CCOC",
            "route": "C.C>>CC,C.O>>CO,CC.CO>>CCOC",
        }]
        result = self.tools.validate_rows(rows)
        self.assertTrue(result["passed"], result["errors"])

    def test_finish_requires_existing_artifacts(self) -> None:
        with self.assertRaises(ValueError):
            self.tools.execute("finish", {
                "status": "success", "summary": "done", "artifacts": ["missing.txt"], "evidence": [],
            })

    def test_background_job_records_terminal_state(self) -> None:
        started = json.loads(self.tools.execute("start_job", {
            "name": "unit-test", "command": "printf 'job-output\\n'",
        }))
        result = None
        for _ in range(100):
            result = json.loads(self.tools.execute("check_job", {
                "job_id": started["job_id"], "tail_lines": 10,
            }))
            if result["status"] != "running":
                break
            time.sleep(0.01)
        self.assertIsNotNone(result)
        self.assertEqual(result["status"], "completed")
        self.assertEqual(result["exit_code"], 0)
        self.assertIn("job-output", result["log_tail"])


class ContextTests(unittest.TestCase):
    def test_compaction_does_not_start_with_orphan_tool(self) -> None:
        messages = [
            {"role": "system", "content": "system"},
            {"role": "user", "content": "task"},
        ]
        for index in range(12):
            messages.extend([
                {"role": "assistant", "content": None, "tool_calls": [{
                    "id": f"call-{index}", "type": "function",
                    "function": {"name": "read_file", "arguments": "{}"},
                }]},
                {"role": "tool", "tool_call_id": f"call-{index}", "content": "x" * 500},
            ])
        compacted = compact_messages(messages, maximum=2000, recent=7)
        self.assertEqual(compacted[0]["role"], "system")
        self.assertEqual(compacted[1]["role"], "user")
        first_history = compacted[3]
        self.assertNotEqual(first_history["role"], "tool")


if __name__ == "__main__":
    unittest.main()
