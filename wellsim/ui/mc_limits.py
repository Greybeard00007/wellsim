"""Limits on Monte Carlo runs when wellsim is hosted as a public demo.

Set ``WELLSIM_PUBLIC_DEMO=1`` to turn them on. Off (the default) nothing changes, so a
local user can still run 2,000 samples on every core.

On, a visitor can:
- run at most ``WELLSIM_MC_MAX_SAMPLES`` samples (default 200) on one worker process;
- start a run only when no other run is going, across all visitors, because a lock
  file is taken with an exclusive create, so two clicks at once cannot both win;
- not fill the disk, because finished runs older than a day are deleted.

The runner re-checks the sample and worker caps itself, so a request that bypasses
the page still cannot start an oversized run.

No Streamlit import here, so the limits are tested without a Streamlit runtime.
"""

from __future__ import annotations

import json
import os
import shutil
import time
from pathlib import Path

DEMO_MAX_WORKERS = 1
DEFAULT_DEMO_MAX_SAMPLES = 200
RUN_MAX_AGE_S = 24 * 3600
# A lock older than this belongs to a runner that died without releasing it. At 200
# samples on one worker a run takes a few minutes, so an hour is generous.
LOCK_STALE_S = 3600
LOCK_NAME = ".active"


def public_demo() -> bool:
    return os.environ.get("WELLSIM_PUBLIC_DEMO", "").strip().lower() in ("1", "true", "yes")


def max_samples() -> int | None:
    """The sample cap in demo mode, or None when there is none."""
    if not public_demo():
        return None
    return int(os.environ.get("WELLSIM_MC_MAX_SAMPLES", DEFAULT_DEMO_MAX_SAMPLES))


def max_workers(cpu_count: int | None = None) -> int:
    cpus = cpu_count if cpu_count is not None else (os.cpu_count() or 1)
    return DEMO_MAX_WORKERS if public_demo() else max(1, cpus)


def check_request(n_samples: int, workers: int) -> str | None:
    """Why this run may not start, or None if it may."""
    cap = max_samples()
    if cap is not None and n_samples > cap:
        return f"The public demo runs at most {cap:,} samples; this asked for {n_samples:,}."
    if workers > max_workers():
        return f"The public demo runs on {max_workers()} worker process; this asked for {workers}."
    return None


def _lock(runs: Path) -> Path:
    return runs / LOCK_NAME


def acquire(runs: Path, key: str, now: float | None = None) -> bool:
    """Take the one-run-at-a-time lock. Always succeeds outside demo mode."""
    if not public_demo():
        return True
    now = time.time() if now is None else now
    runs.mkdir(parents=True, exist_ok=True)
    lock = _lock(runs)
    if lock.exists():
        try:
            started = json.loads(lock.read_text(encoding="utf-8"))["started"]
        except (OSError, ValueError, KeyError):
            started = 0.0
        if now - started < LOCK_STALE_S:
            return False
        lock.unlink(missing_ok=True)
    try:
        fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError:
        return False
    with os.fdopen(fd, "w", encoding="utf-8") as f:
        json.dump({"key": key, "started": now}, f)
    return True


def release(runs: Path, key: str) -> None:
    """Drop the lock if this run holds it."""
    lock = _lock(runs)
    try:
        if json.loads(lock.read_text(encoding="utf-8")).get("key") == key:
            lock.unlink(missing_ok=True)
    except (OSError, ValueError):
        pass


def busy(runs: Path, now: float | None = None) -> bool:
    """True when another run holds a live lock (demo mode only)."""
    if not public_demo() or not _lock(runs).exists():
        return False
    try:
        started = json.loads(_lock(runs).read_text(encoding="utf-8"))["started"]
    except (OSError, ValueError, KeyError):
        return False
    now = time.time() if now is None else now
    return now - started < LOCK_STALE_S


def prune(runs: Path, now: float | None = None) -> list[str]:
    """Delete finished or abandoned runs older than a day (demo mode only). Returns
    the names removed. A run still being written to is left alone."""
    if not public_demo() or not runs.is_dir():
        return []
    now = time.time() if now is None else now
    removed = []
    for d in runs.iterdir():
        if not d.is_dir():
            continue
        newest = max((p.stat().st_mtime for p in d.iterdir()), default=d.stat().st_mtime)
        if now - newest > RUN_MAX_AGE_S:
            shutil.rmtree(d, ignore_errors=True)
            removed.append(d.name)
    return removed
