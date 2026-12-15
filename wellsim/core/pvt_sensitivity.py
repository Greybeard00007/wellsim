"""M4-5: the required PVT sensitivity run for a black-oil case (owner decision 5,
docs/M4-design.md).

``run(case)`` solves the case three times, one factor moved at a time from the base case:

    base        the case as given (Vasquez-Beggs primary by default, the case's emulsion)
    correlation Rs/Pb and Bo switched to the other correlation (VB <-> Standing)
    emulsion    emulsion switched (tight/medium/loose -> none, none -> tight)

and reports side by side: blowout rate (oil, gas, water), kill rate, static-hold kill mud
weight, shoe pressure during the kill against fracture pressure, and the relief-well pump
pressure when the case has a relief well.

Pass criterion (owner confirmed 25%, 25 Sep 2026): the VB-Standing difference in DYNAMIC
shoe pressure is under 25% of the smaller of the two correlations' margins to fracture.
Beyond that the result is FLAGGED. Wording is fixed by the design: agreement means the
answer does not hinge on the correlation choice, NOT that the model is right (both are
regressions of the same functional form); disagreement means the answer rides on the fluid,
so get lab PVT data or widen the fluid ranges.

Kick tolerance and maximum casing pressure during a conventional kill need the transient
model and are NOT produced here (Stage 2).
"""

from __future__ import annotations

import math
import time
from typing import Any

from wellsim.core.constants import PSI_PER_PPG_FT

__all__ = ["run", "SHOE_CRITERION", "static_hold_mud_weight_ppg", "format_report"]

SHOE_CRITERION = 0.25


def static_hold_mud_weight_ppg(case) -> float:
    """Mud weight whose column from the exit to the sandface TVD exactly balances p_r,
    on the 0.052 basis (core/units.py, audit S1): (p_r - p_exit) / (0.052 TVD)."""
    tvd = case.well.md_to_tvd(case.reservoir.depth_md)
    return (case.reservoir.pressure - case.exit.ambient_pressure) / (PSI_PER_PPG_FT * tvd)


def _variant(case, **fluid_or_corr):
    d = case.model_dump()
    for k, v in fluid_or_corr.items():
        if k in ("rs_pb", "bo"):
            d.setdefault("options", {}).setdefault("correlations", {})[k] = v
        else:
            d["fluid"][k] = v
    return type(case).model_validate(d)


def _row(label: str, case, result) -> dict[str, Any]:
    k = result.kill or {}
    q_k = (k.get("q_k_min") or {}).get("q_k_min_bpm")
    shoe = k.get("shoe") or {}
    rw = k.get("relief_well") or {}
    pump = (rw.get("at_kill") or {}).get("p_pump_psig")
    c = case.options.correlations
    return {
        "label": label,
        "rs_pb": c.rs_pb, "bo": c.bo, "emulsion": case.fluid.emulsion,
        "flowing": result.flowing,
        "q_o_stbd": result.oil_rate, "q_g_mscfd": result.gas_rate, "q_w_stbd": result.water_rate,
        "pwf_psia": result.pwf,
        "q_k_min_bpm": q_k,
        "static_hold_ppg": static_hold_mud_weight_ppg(case),
        "p_shoe_dynamic_psia": shoe.get("p_dynamic_psia"),
        "p_fracture_psia": shoe.get("p_fracture_psia"),
        "shoe_margin_psi": shoe.get("dynamic_margin_psi"),
        "p_pump_psig": pump,
        "seconds": result.elapsed_s,
    }


def run(case, *, solver=None) -> dict[str, Any]:
    """The three solves and the verdict. ``solver`` defaults to ``core.solver.solve``."""
    if case.fluid.type != "black_oil":
        raise ValueError("pvt_sensitivity is for black-oil cases")
    if solver is None:
        from wellsim.core.solver import solve as solver
    t0 = time.perf_counter()
    c = case.options.correlations
    other = "standing" if c.rs_pb == "vasquez_beggs" else "vasquez_beggs"
    other_emulsion = "none" if case.fluid.emulsion != "none" else "tight"
    cases = [
        ("base", case),
        ("correlation", _variant(case, rs_pb=other, bo=other)),
        ("emulsion", _variant(case, emulsion=other_emulsion)),
    ]
    rows = [_row(label, cs, solver(cs)) for label, cs in cases]
    base, corr = rows[0], rows[1]
    verdict: dict[str, Any] = {"criterion": SHOE_CRITERION}
    p_a, p_b = base["p_shoe_dynamic_psia"], corr["p_shoe_dynamic_psia"]
    m_a, m_b = base["shoe_margin_psi"], corr["shoe_margin_psi"]
    if None in (p_a, p_b, m_a, m_b):
        verdict.update({"evaluable": False, "flag": False, "text": (
            "the shoe criterion is not evaluable: it needs a kill rate (dynamic_kill), a casing shoe and "
            "well.formation_strength in the case")})
    else:
        diff = abs(p_a - p_b)
        m_small = min(m_a, m_b)
        ratio = math.inf if m_small <= 0.0 else diff / m_small
        flag = not (ratio < SHOE_CRITERION)
        verdict.update({"evaluable": True, "shoe_difference_psi": diff, "smaller_margin_psi": m_small,
                        "ratio": ratio, "flag": flag})
        if flag:
            verdict["text"] = (
                f"FLAGGED: the VB-Standing shoe-pressure difference is {diff:.0f} psi, "
                + ("and a correlation leaves no margin to fracture" if m_small <= 0.0 else
                   f"{ratio:.1%} of the smaller margin to fracture ({m_small:.0f} psi), above the "
                   f"{SHOE_CRITERION:.0%} criterion")
                + ". The answer rides on the fluid: get lab PVT data (tier A) or widen the fluid ranges.")
        else:
            verdict["text"] = (
                f"the VB-Standing shoe-pressure difference is {diff:.0f} psi, {ratio:.1%} of the smaller "
                f"margin to fracture ({m_small:.0f} psi), under the {SHOE_CRITERION:.0%} criterion. This means "
                "the answer does not hinge on the correlation choice, NOT that the model is right: both "
                "correlations are regressions of the same functional form.")
    return {"rows": rows, "verdict": verdict, "seconds": time.perf_counter() - t0,
            "not_produced": "kick tolerance and maximum casing pressure in a conventional kill need the "
                            "transient model (Stage 2)"}


def _f(x, fmt):
    return "n/a" if x is None else format(x, fmt)


def format_report(rep: dict[str, Any]) -> str:
    """80-column text: one block per run, then the verdict."""
    lines = ["PVT sensitivity (M4-5)", ""]
    for r in rep["rows"]:
        lines.append(f"{r['label']}: Rs/Pb {r['rs_pb']}, Bo {r['bo']}, emulsion {r['emulsion']}")
        lines.append(f"  q_o {_f(r['q_o_stbd'], ',.0f')} stb/d   q_g {_f(r['q_g_mscfd'], ',.0f')} Mscf/d"
                     f"   q_w {_f(r['q_w_stbd'], ',.0f')} stb/d")
        lines.append(f"  kill rate {_f(r['q_k_min_bpm'], '.2f')} bbl/min   static hold "
                     f"{_f(r['static_hold_ppg'], '.2f')} ppg   pump {_f(r['p_pump_psig'], ',.0f')} psig")
        lines.append(f"  shoe {_f(r['p_shoe_dynamic_psia'], ',.0f')} psia against fracture "
                     f"{_f(r['p_fracture_psia'], ',.0f')} psia (margin {_f(r['shoe_margin_psi'], ',.0f')} psi)")
        lines.append("")
    import textwrap

    lines.extend(textwrap.wrap(rep["verdict"]["text"], 78))
    lines.append("")
    lines.extend(textwrap.wrap("Not produced: " + rep["not_produced"], 78))
    return "\n".join(lines)
