#!/usr/bin/env python3
"""Small state-control helper for the Celluquence v2 mission.

Only writes inside results/celluquence_v2_model_hardening/state/.
"""
from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "reproduced" / "pipeline"
STATE = OUT / "state"


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def load_ledger() -> dict:
    return json.loads((STATE / "task_ledger.json").read_text(encoding="utf-8"))


def save_ledger(ledger: dict) -> None:
    ledger["updated_utc"] = utc_now()
    (STATE / "task_ledger.json").write_text(json.dumps(ledger, indent=2), encoding="utf-8")


def get_wp(ledger: dict, wp_id: str) -> dict:
    for w in ledger["work_packages"]:
        if w["id"] == wp_id:
            return w
    raise KeyError(wp_id)


def update_wp(
    wp_id: str,
    status: str,
    artifacts: list[str] | None = None,
    checks_passed: int = 0,
    checks_total: int = 0,
    last_error: str | None = None,
    increment_attempt: bool = True,
) -> dict:
    ledger = load_ledger()
    w = get_wp(ledger, wp_id)
    if increment_attempt:
        w["attempts"] = int(w.get("attempts", 0)) + 1
    w["status"] = status
    if artifacts is not None:
        w["artifacts"] = artifacts
    w["checks_passed"] = int(checks_passed)
    w["checks_total"] = int(checks_total)
    w["last_error"] = last_error
    w["updated_utc"] = utc_now()
    save_ledger(ledger)
    return w


def append_log(line: str) -> None:
    with (STATE / "execution.log").open("a", encoding="utf-8") as f:
        f.write(f"{utc_now()} | {line}\n")


def add_root_cause(entry: dict) -> None:
    entry = dict(entry)
    entry.setdefault("utc", utc_now())
    with (STATE / "root_cause_register.jsonl").open("a", encoding="utf-8") as f:
        f.write(json.dumps(entry, ensure_ascii=False) + "\n")
