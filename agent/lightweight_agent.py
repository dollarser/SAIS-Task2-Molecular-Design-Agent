#!/usr/bin/env python3
"""Lightweight, resumable, tool-using scientific agent.

The runtime targets OpenAI-compatible chat-completions APIs, including the
organiser logging proxy used with DeepSeek.  Scientific knowledge belongs in a
task YAML and project documents; this module only owns orchestration, durable
history, context compaction, and the tool loop.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import httpx
import yaml

from scientific_tools import ScientificTools


def now() -> str:
    return datetime.now(timezone.utc).isoformat()


def append_jsonl(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a", encoding="utf-8") as handle:
        handle.write(json.dumps(payload, ensure_ascii=False, default=str) + "\n")


@dataclass
class TaskConfig:
    name: str
    objective: str
    model: str
    max_turns: int
    max_context_chars: int
    recent_messages: int
    documents: list[str]
    read_roots: list[str]
    completion_requirements: list[str]
    system_guidance: str

    @classmethod
    def load(cls, path: Path) -> "TaskConfig":
        raw = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
        required = ("name", "objective")
        missing = [key for key in required if not raw.get(key)]
        if missing:
            raise ValueError(f"task config misses: {', '.join(missing)}")
        return cls(
            name=str(raw["name"]),
            objective=str(raw["objective"]),
            model=str(raw.get("model", "deepseek-v4-flash")),
            max_turns=int(raw.get("max_turns", 40)),
            max_context_chars=int(raw.get("max_context_chars", 120_000)),
            recent_messages=int(raw.get("recent_messages", 18)),
            documents=[str(item) for item in raw.get("documents", [])],
            read_roots=[str(item) for item in raw.get("read_roots", [])],
            completion_requirements=[str(item) for item in raw.get("completion_requirements", [])],
            system_guidance=str(raw.get("system_guidance", "")),
        )


class DurableSession:
    def __init__(self, workspace: Path):
        self.workspace = workspace
        self.workspace.mkdir(parents=True, exist_ok=True)
        self.state_path = workspace / "state.json"
        self.events_path = workspace / "events.jsonl"

    def event(self, event: str, **payload: Any) -> None:
        append_jsonl(self.events_path, {"timestamp": now(), "event": event, **payload})

    def save(self, messages: list[dict[str, Any]], turn: int, finished: dict[str, Any] | None) -> None:
        temporary = self.state_path.with_suffix(".json.tmp")
        temporary.write_text(
            json.dumps(
                {"updated_at": now(), "turn": turn, "finished": finished, "messages": messages},
                ensure_ascii=False,
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )
        temporary.replace(self.state_path)

    def load(self) -> tuple[list[dict[str, Any]], int, dict[str, Any] | None]:
        payload = json.loads(self.state_path.read_text(encoding="utf-8"))
        return payload["messages"], int(payload.get("turn", 0)), payload.get("finished")


class CompatibleChatClient:
    def __init__(self, url: str, api_key: str, timeout: float, retries: int, events: DurableSession):
        self.url = url
        self.api_key = api_key
        self.timeout = timeout
        self.retries = retries
        self.events = events

    def complete(self, *, model: str, messages: list[dict[str, Any]], tools: list[dict[str, Any]],
                 max_tokens: int, temperature: float) -> dict[str, Any]:
        request = {
            "model": model,
            "messages": messages,
            # Send the same complete schema on every turn.  Omitting it after
            # a tool result caused earlier OpenAI-compatible sessions to lose
            # their ability to call tools.
            "tools": tools,
            "tool_choice": "auto",
            "temperature": temperature,
            "stream": False,
            "max_tokens": max_tokens,
        }
        self.events.event(
            "api_request",
            request=request,
        )
        headers = {"Authorization": f"Bearer {self.api_key}", "Content-Type": "application/json"}
        last_error: Exception | None = None
        for attempt in range(1, self.retries + 1):
            try:
                with httpx.Client(timeout=self.timeout) as client:
                    response = client.post(self.url, headers=headers, json=request)
                response.raise_for_status()
                payload = response.json()
                message = payload["choices"][0]["message"]
                self.events.event(
                    "api_response",
                    attempt=attempt,
                    finish_reason=payload["choices"][0].get("finish_reason"),
                    usage=payload.get("usage", {}),
                    message=message,
                )
                return message
            except (httpx.HTTPError, KeyError, ValueError) as error:
                last_error = error
                self.events.event("api_error", attempt=attempt, error=f"{type(error).__name__}: {error}")
                if attempt < self.retries:
                    time.sleep(min(2 ** (attempt - 1), 8))
        assert last_error is not None
        raise RuntimeError(f"API failed after {self.retries} attempts: {last_error}")


def message_chars(messages: list[dict[str, Any]]) -> int:
    return sum(len(json.dumps(message, ensure_ascii=False, default=str)) for message in messages)


def compact_messages(messages: list[dict[str, Any]], maximum: int, recent: int) -> list[dict[str, Any]]:
    """Deterministically compact old turns without orphaning tool responses."""
    if message_chars(messages) <= maximum or len(messages) <= recent + 2:
        return messages
    prefix = messages[:2]
    start = max(2, len(messages) - recent)
    while start > 2 and messages[start].get("role") == "tool":
        start -= 1
    dropped = messages[2:start]
    digest_lines = []
    for message in dropped:
        role = message.get("role", "unknown")
        if role == "assistant" and message.get("tool_calls"):
            names = [call.get("function", {}).get("name", "unknown") for call in message["tool_calls"]]
            digest_lines.append(f"assistant called: {', '.join(names)}")
        content = str(message.get("content") or "").replace("\n", " ")
        if content:
            digest_lines.append(f"{role}: {content[:600]}")
    digest = "Deterministic digest of older turns:\n" + "\n".join(digest_lines[-80:])
    return [*prefix, {"role": "user", "content": digest[:12_000]}, *messages[start:]]


def system_prompt(config: TaskConfig) -> str:
    documents = "\n".join(f"- {item}" for item in config.documents) or "- none"
    requirements = "\n".join(f"- {item}" for item in config.completion_requirements) or "- none"
    return f"""You are a lightweight autonomous scientific coding agent.
Work inside the provided repository and pursue the objective through evidence-driven iterations.
Use tools rather than claiming actions. Read relevant project documents before changing the method.
You may inspect literature, edit code, run foreground checks, launch long experiments, inspect their
artifacts, repair failures, compare branches, and validate outputs. Treat model proxy scores as local
evidence, never as official competition scores. Preserve unrelated files and existing results.

Relevant documents:
{documents}

Completion requirements:
{requirements}

Call finish only after the objective is achieved or genuinely blocked. Include artifact paths and an
evidence-based summary. For long work use start_job and return on later turns to check_job; do not busy-poll.
{config.system_guidance}"""


def initial_messages(config: TaskConfig) -> list[dict[str, Any]]:
    return [
        {"role": "system", "content": system_prompt(config)},
        {"role": "user", "content": config.objective},
    ]


def run(args: argparse.Namespace) -> int:
    repository = args.repository.resolve()
    task_path = args.task.resolve()
    config = TaskConfig.load(task_path)
    workspace = args.workspace.resolve()
    session = DurableSession(workspace)
    read_roots = [
        (repository / item).resolve() if not Path(item).is_absolute() else Path(item).resolve()
        for item in config.read_roots
    ]
    tools = ScientificTools(
        repository=repository,
        workspace=workspace,
        session=session,
        additional_read_roots=read_roots,
    )

    if args.check:
        print(json.dumps({
            "task": config.name,
            "model": args.model or config.model,
            "repository": str(repository),
            "workspace": str(workspace),
            "tools": [item["function"]["name"] for item in tools.schemas],
            "documents": config.documents,
            "read_roots": [str(item) for item in read_roots],
        }, ensure_ascii=False, indent=2))
        return 0

    if args.resume and session.state_path.is_file():
        snapshot = workspace / "task_snapshot.yaml"
        if snapshot.is_file() and snapshot.read_bytes() != task_path.read_bytes():
            raise RuntimeError("task YAML changed since this session started; use a new workspace")
        messages, turn, finished = session.load()
        if finished:
            print(json.dumps(finished, ensure_ascii=False, indent=2))
            return 0
        session.event("session_resumed", turn=turn)
    else:
        messages, turn, finished = initial_messages(config), 0, None
        task_bytes = task_path.read_bytes()
        (workspace / "task_snapshot.yaml").write_bytes(task_bytes)
        session.event(
            "session_started",
            task=config.name,
            task_path=str(task_path),
            task_sha256=hashlib.sha256(task_bytes).hexdigest(),
            objective=config.objective,
            model=args.model or config.model,
        )
        session.save(messages, turn, finished)

    api_key = os.environ.get(args.api_key_env)
    if not api_key:
        raise RuntimeError(f"missing API key environment variable: {args.api_key_env}")
    client = CompatibleChatClient(args.url, api_key, args.timeout, args.retries, session)
    consecutive_text_turns = 0

    while turn < config.max_turns:
        messages = compact_messages(messages, config.max_context_chars, config.recent_messages)
        turn += 1
        message = client.complete(
            model=args.model or config.model,
            messages=messages,
            tools=tools.schemas,
            max_tokens=args.max_tokens,
            temperature=args.temperature,
        )
        messages.append(message)
        calls = message.get("tool_calls") or []
        if not calls:
            consecutive_text_turns += 1
            if message.get("content"):
                print(message["content"])
            if consecutive_text_turns >= 3:
                session.event("session_stopped", reason="three consecutive text-only turns", turn=turn)
                session.save(messages, turn, None)
                return 2
            messages.append({
                "role": "user",
                "content": "Continue working with tools. Call finish only when the objective is achieved or genuinely blocked.",
            })
            session.save(messages, turn, None)
            continue

        consecutive_text_turns = 0
        for call in calls:
            function = call.get("function", {})
            name = function.get("name", "")
            try:
                arguments = json.loads(function.get("arguments") or "{}")
                if not isinstance(arguments, dict):
                    raise ValueError("tool arguments must be a JSON object")
                result = tools.execute(name, arguments)
            except Exception as error:
                result = f"TOOL_ERROR {type(error).__name__}: {error}"
                session.event("tool_error", tool=name, error=result)
            messages.append({"role": "tool", "tool_call_id": call["id"], "content": result})
            if tools.finished is not None:
                finished = tools.finished
        session.save(messages, turn, finished)
        if finished is not None:
            print(json.dumps(finished, ensure_ascii=False, indent=2))
            return 0 if finished.get("status") == "success" else 3

    session.event("session_stopped", reason="turn budget exhausted", turn=turn)
    session.save(messages, turn, None)
    print(f"turn budget exhausted; resume with --resume ({workspace})")
    return 2


def parser() -> argparse.ArgumentParser:
    result = argparse.ArgumentParser(description=__doc__)
    result.add_argument("--task", type=Path, required=True, help="task YAML")
    result.add_argument("--repository", type=Path, default=Path.cwd())
    result.add_argument("--workspace", type=Path, required=True)
    result.add_argument("--url", default="http://127.0.0.1:8080/v1/chat/completions")
    result.add_argument("--api-key-env", default="DEEPSEEK_API_KEY")
    result.add_argument("--model")
    result.add_argument("--max-tokens", type=int, default=6000)
    result.add_argument("--temperature", type=float, default=0.2)
    result.add_argument("--timeout", type=float, default=240.0)
    result.add_argument("--retries", type=int, default=3)
    result.add_argument("--resume", action="store_true")
    result.add_argument("--check", action="store_true", help="validate config and print tool inventory without API access")
    return result


if __name__ == "__main__":
    raise SystemExit(run(parser().parse_args()))
