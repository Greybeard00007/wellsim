"""Run a Monte Carlo case outside the Streamlit process.

    python -m wellsim.ui.mc_runner <case.json> <run_dir> [workers] [lock_key runs_dir]

The UI starts this as a subprocess so a multi-minute run neither blocks the page nor
spawns a process pool from inside the Streamlit server (the pool spawns on Windows and
needs a real ``__main__`` guard, which this module has). Writes into ``run_dir``:
progress.txt (one line per progress message), summary.md, result.json, and done or
error.txt at the end.

In public demo mode (``wellsim.ui.mc_limits``) it refuses a run over the caps, and it
releases the one-run-at-a-time lock when it finishes, however it finishes.
"""

from __future__ import annotations

import json
import sys
import traceback
from pathlib import Path


def main(argv: list[str]) -> int:
    case_path, run_dir = Path(argv[1]), Path(argv[2])
    workers = int(argv[3]) if len(argv) > 3 else None
    lock_key, runs = (argv[4], Path(argv[5])) if len(argv) > 5 else (None, None)
    run_dir.mkdir(parents=True, exist_ok=True)
    prog = (run_dir / "progress.txt").open("a", encoding="utf-8")

    def progress(msg: str) -> None:
        prog.write(msg.rstrip() + "\n")
        prog.flush()

    try:
        from wellsim.cases.schema import Case
        from wellsim.core import montecarlo
        from wellsim.core.pvt import collect_range_warnings
        from wellsim.ui import mc_limits

        case = Case.model_validate(json.loads(case_path.read_text(encoding="utf-8")))
        refusal = mc_limits.check_request(case.mc.n_samples, workers or case.mc.workers)
        if refusal:
            raise ValueError(refusal)
        progress(f"starting {case.mc.n_samples} samples")
        with collect_range_warnings():
            res = montecarlo.run(case, workers=workers, progress=progress)
        (run_dir / "summary.md").write_text(montecarlo.summary_markdown(res), encoding="utf-8")
        (run_dir / "result.json").write_text(json.dumps({
            "percentiles": res.percentiles, "ranking": res.ranking, "solved": res.solved,
            "survivors": res.survivors, "filtered_out": res.filtered_out, "failures": res.failures,
            "kill_failures": res.kill_failures, "warnings": res.warnings, "notes": res.notes,
            "elapsed_s": res.elapsed_s, "samples": res.samples,
        }, default=str), encoding="utf-8")
        (run_dir / "done").write_text("ok", encoding="utf-8")
        return 0
    except Exception:  # noqa: BLE001 - the UI shows the traceback
        (run_dir / "error.txt").write_text(traceback.format_exc(), encoding="utf-8")
        return 1
    finally:
        prog.close()
        if lock_key is not None:
            from wellsim.ui import mc_limits

            mc_limits.release(runs, lock_key)


if __name__ == "__main__":
    sys.exit(main(sys.argv))
