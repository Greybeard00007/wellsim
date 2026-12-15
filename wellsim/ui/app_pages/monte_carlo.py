import json
import subprocess
import sys
from pathlib import Path

import altair as alt
import pandas as pd
import streamlit as st

from wellsim.ui import mc_limits
from wellsim.ui import views as V
from wellsim.ui.state import case_key

ROOT = Path(__file__).resolve().parents[3]
RUNS = ROOT / "out" / "mc_runs"

st.title("Monte Carlo", anchor=False)
st.caption("Forward Monte Carlo on blowout rate, static-hold mud weight and kill rate (mc-1): Latin "
           "hypercube on the ranges in the case's mc block. A rate band, if given, filters the forward "
           "samples; it is never an input. Gas and gas-water cases only for now.")

d = st.session_state.case
case = V.require_valid(d)
if d["fluid"]["type"] != "dry_gas":
    st.info("Monte Carlo is not wired for black-oil cases yet (docs/TODO-M4.md).", icon=":material/info:")
    st.stop()
if case.mc is None:
    st.info("This case has no mc block. Add one on **Build the case > Advanced (YAML)**; the example "
            "mc_wgr.json shows the format.", icon=":material/info:")
    st.stop()

CAP = mc_limits.max_samples()
MAX_WORKERS = mc_limits.max_workers()
mc_limits.prune(RUNS)
if CAP is not None:
    st.info(f"Public demo: at most {CAP:,} samples on one worker, one run at a time across all "
            "visitors. Run wellsim locally for full-size runs.", icon=":material/info:")

with st.form("mc_form", border=False):
    c1, c2, c3 = st.columns(3)
    with c1:
        n = st.number_input("Samples", min_value=2, max_value=CAP,
                            value=min(int(case.mc.n_samples), CAP or int(case.mc.n_samples)), step=100,
                            help="mc_wgr at 2,000 samples took about 8 minutes on 8 cores")
    with c2:
        workers = st.number_input("Worker processes", min_value=1, max_value=MAX_WORKERS,
                                  value=min(MAX_WORKERS, max(1, int(case.mc.workers))))
    with c3:
        seed = st.number_input("Seed", value=int(case.mc.seed), step=1)
    go = st.form_submit_button("Start Monte Carlo", type="primary", icon=":material/play_arrow:")

run_case = json.loads(json.dumps(d))
run_case["mc"]["n_samples"] = int(n)
run_case["mc"]["seed"] = int(seed)
key = case_key(run_case, "mc")
run_dir = RUNS / key

refusal = mc_limits.check_request(int(n), int(workers)) if go else None
if go and refusal:
    st.error(refusal, icon=":material/block:")
    go = False
if go and not mc_limits.acquire(RUNS, key):
    st.warning("Another visitor's Monte Carlo run is in progress. The public demo runs one at a time; "
               "try again in a few minutes.", icon=":material/hourglass_top:")
    go = False
if go:
    run_dir.mkdir(parents=True, exist_ok=True)
    for f in ("done", "error.txt", "progress.txt"):
        (run_dir / f).unlink(missing_ok=True)
    (run_dir / "case.json").write_text(json.dumps(run_case), encoding="utf-8")
    subprocess.Popen([sys.executable, "-m", "wellsim.ui.mc_runner", str(run_dir / "case.json"), str(run_dir),
                      str(int(workers)), key, str(RUNS)], cwd=str(ROOT))
    st.session_state["mc_started"] = key


@st.fragment(run_every="3s")
def status_panel():
    if (run_dir / "done").exists() or (run_dir / "error.txt").exists() or not run_dir.exists():
        return
    lines = (run_dir / "progress.txt").read_text(encoding="utf-8").splitlines() if (run_dir / "progress.txt").exists() else []
    with st.container(border=True):
        st.markdown(":material/hourglass_top: **Running** (the page updates itself; you can switch pages)")
        for line in lines[-6:]:
            st.caption(line)


if not run_dir.exists():
    st.info("Set the run size and press **Start Monte Carlo**.", icon=":material/casino:")
    st.stop()
if (run_dir / "error.txt").exists():
    st.error("The run failed.", icon=":material/error:")
    st.code((run_dir / "error.txt").read_text(encoding="utf-8"))
    st.stop()
if not (run_dir / "done").exists():
    status_panel()
    if st.button("Check again", icon=":material/refresh:"):
        st.rerun()
    st.stop()

res = json.loads((run_dir / "result.json").read_text(encoding="utf-8"))
p = res["percentiles"]
LABEL = {"q_g": ("Blowout gas rate", "Mscf/d", ",.0f"), "rho_static": ("Static-hold mud weight", "ppg", ".2f"),
         "q_k_min": ("Minimum kill rate", "bbl/min", ".1f")}
for var, (label, unit, spec) in LABEL.items():
    if var not in p or not p[var]:
        continue
    pv = p[var]
    with st.container(horizontal=True):
        for tag, word in (("p10", "10th percentile"), ("p50", "median"), ("p90", "90th percentile")):
            st.metric(f"{label}, {word}", V.fmt(pv.get(tag), spec, unit), border=True)
samples = pd.DataFrame(res["samples"])
if len(samples) and "q_g" in samples:
    ok = samples[samples["ok"] == True]  # noqa: E712
    st.altair_chart(alt.Chart(ok).mark_bar().encode(
        x=alt.X("q_g:Q", bin=alt.Bin(maxbins=40), title="Blowout gas rate, Mscf/d"),
        y=alt.Y("count():Q", title="Samples")).properties(height=260))
with st.expander("Full summary", icon=":material/description:"):
    st.markdown((run_dir / "summary.md").read_text(encoding="utf-8"))
st.download_button("Download samples as CSV", samples.to_csv(index=False), file_name="mc_samples.csv",
                   mime="text/csv", icon=":material/download:")
