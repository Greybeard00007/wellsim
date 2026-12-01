"""Shared state and helpers for the Streamlit UI. No physics here: the UI builds a case dict,
validates it through the schema, and hands it to the same pure functions the tests call.

The working case lives in ``st.session_state["case"]`` as a plain dict in canonical
oilfield units (``Case.model_dump(mode="json")``). Results live in
``st.session_state["results"]`` keyed by a hash of the case JSON and the run kind, so a page
switch never recomputes and an edited case never shows a stale result as current.
"""

from __future__ import annotations

import copy
import hashlib
import json
import time
from pathlib import Path
from typing import Any

import yaml
from pydantic import ValidationError

from wellsim.cases.schema import Case

EXAMPLES_DIR = Path(__file__).resolve().parents[1] / "cases" / "examples"
MAX_RESULTS = 24  # per browser session

__all__ = [
    "EXAMPLES_DIR", "list_examples", "load_example_dict", "case_from_yaml_text", "case_to_yaml",
    "validate", "case_key", "strip_kill", "run_solve", "describe_errors", "field_help",
]


def list_examples() -> list[str]:
    return sorted(p.name for p in EXAMPLES_DIR.iterdir() if p.suffix in (".yaml", ".yml", ".json"))


def _dict_from_text(text: str) -> dict:
    data = yaml.safe_load(text)  # JSON is valid YAML
    if not isinstance(data, dict):
        raise ValueError("the top level of a case file must be a mapping")
    return data


def case_from_yaml_text(text: str) -> dict:
    """Validated canonical dict from YAML or JSON text (units converted at the boundary)."""
    return Case.model_validate(_dict_from_text(text)).model_dump(mode="json")


def load_example_dict(name: str) -> dict:
    return case_from_yaml_text((EXAMPLES_DIR / name).read_text(encoding="utf-8"))


def case_to_yaml(d: dict) -> str:
    header = "# wellsim case, canonical oilfield units (psia, degF, ft, in, md, cp, ppg, stb/d, Mscf/d)\n"
    return header + yaml.safe_dump(d, sort_keys=False, default_flow_style=False)


def validate(d: dict) -> tuple[Case | None, list[str]]:
    """(Case, []) or (None, readable errors)."""
    try:
        return Case.model_validate(copy.deepcopy(d)), []
    except ValidationError as e:
        return None, describe_errors(e)
    except (ValueError, TypeError) as e:
        return None, [str(e)]


def describe_errors(e: ValidationError) -> list[str]:
    out = []
    for err in e.errors():
        loc = ".".join(str(x) for x in err.get("loc", ()) if not str(x).startswith("function-"))
        msg = err.get("msg", "")
        out.append(f"{loc}: {msg}" if loc else msg)
    return out


def case_key(d: dict, kind: str) -> str:
    blob = json.dumps(d, sort_keys=True, default=str) + "|" + kind
    return hashlib.sha256(blob.encode()).hexdigest()[:16]


def strip_kill(d: dict) -> dict:
    """The case without the kill blocks: the blowout rate alone, without the kill search."""
    e = copy.deepcopy(d)
    for k in ("dynamic_kill", "relief_well", "mc"):
        e[k] = None
    return e


def run_solve(d: dict) -> dict[str, Any]:
    """Solve and return a plain record: the Result object, or the error text. Never raises,
    so a refused case (supersonic, not evaluable, out of the gas region) reads as a message."""
    from wellsim.core.solver import solve

    t0 = time.perf_counter()
    case, errors = validate(d)
    if case is None:
        return {"ok": False, "error": "; ".join(errors), "seconds": 0.0}
    try:
        res = solve(case)
    except Exception as e:  # noqa: BLE001 - every refusal is reported, not hidden
        return {"ok": False, "error": f"{type(e).__name__}: {e}", "seconds": time.perf_counter() - t0}
    return {"ok": True, "result": res, "seconds": time.perf_counter() - t0}


def field_help(model, name: str) -> str | None:
    f = model.model_fields.get(name)
    return None if f is None else f.description
