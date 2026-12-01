"""Small input helpers for the case builder: every field reads its current value from the
case dict and its help text from the schema's own field description, so the form and the
schema cannot drift apart on what a field means."""

from __future__ import annotations

import math
from typing import Any

import pandas as pd
import streamlit as st

from wellsim.ui.state import field_help


def _key(section: str, name: str) -> str:
    return f"{section}.{name}.{st.session_state.case_rev}"


def num(model, section: str, d: dict, name: str, label: str, *, optional: bool = False,
        step: float | None = None, fmt: str | None = None, min_value: float | None = None,
        max_value: float | None = None) -> float | None:
    """number_input bound to d[name]. ``optional`` allows an empty box, which means None
    (the schema default, which the solver then reports as an assumption)."""
    v = d.get(name)
    if v is None and not optional:
        v = 0.0
    kw: dict[str, Any] = {"key": _key(section, name), "help": field_help(model, name)}
    if step is not None:
        kw["step"] = step
    if fmt is not None:
        kw["format"] = fmt
    if min_value is not None:
        kw["min_value"] = min_value
    if max_value is not None:
        kw["max_value"] = max_value
    if optional:
        kw["placeholder"] = "default"
    out = st.number_input(label, value=None if v is None else float(v), **kw)
    return None if out is None else float(out)


def choice(model, section: str, d: dict, name: str, label: str, options: list, fmt=None) -> Any:
    v = d.get(name, options[0])
    idx = options.index(v) if v in options else 0
    return st.selectbox(label, options, index=idx, key=_key(section, name), help=field_help(model, name),
                        format_func=fmt or (lambda x: str(x).replace("_", " ")))


def flag(model, section: str, d: dict, name: str, label: str) -> bool:
    return st.toggle(label, value=bool(d.get(name)), key=_key(section, name), help=field_help(model, name))


def table(section: str, rows: list[dict] | None, columns: dict[str, Any], *, num_rows: str = "dynamic",
          height: int | None = None) -> list[dict]:
    """data_editor over a list of dicts; empty rows are dropped and NaN becomes None."""
    df = pd.DataFrame(rows or [], columns=list(columns))
    kw: dict[str, Any] = {}
    if height is not None:
        kw["height"] = height
    edited = st.data_editor(df, column_config=columns, num_rows=num_rows, hide_index=True,
                            key=_key(section, "table"), **kw)
    out = []
    for rec in edited.to_dict("records"):
        clean = {k: (None if (isinstance(v, float) and math.isnan(v)) else v) for k, v in rec.items()}
        if all(v is None or v == "" for v in clean.values()):
            continue
        out.append(clean)
    return out
