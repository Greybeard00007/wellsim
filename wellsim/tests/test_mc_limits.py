"""Public demo limits on Monte Carlo runs (wellsim.ui.mc_limits). COMPUTED: behaviour
checks, no physics values."""

from __future__ import annotations

import json
import os
import time

import pytest

from wellsim.ui import mc_limits, mc_runner


@pytest.fixture
def demo(monkeypatch):
    monkeypatch.setenv("WELLSIM_PUBLIC_DEMO", "1")
    monkeypatch.delenv("WELLSIM_MC_MAX_SAMPLES", raising=False)


def test_local_use_is_unlimited(monkeypatch, tmp_path):
    monkeypatch.delenv("WELLSIM_PUBLIC_DEMO", raising=False)
    assert mc_limits.max_samples() is None
    assert mc_limits.max_workers(cpu_count=8) == 8
    assert mc_limits.check_request(5000, 1) is None
    assert mc_limits.acquire(tmp_path, "a") and mc_limits.acquire(tmp_path, "b")
    assert not mc_limits.busy(tmp_path)


def test_demo_caps_samples_and_workers(demo):
    assert mc_limits.max_samples() == 200
    assert mc_limits.max_workers(cpu_count=8) == 1
    assert mc_limits.check_request(200, 1) is None
    assert "at most 200" in mc_limits.check_request(201, 1)
    assert "1 worker" in mc_limits.check_request(200, 2)


def test_demo_cap_can_be_set(demo, monkeypatch):
    monkeypatch.setenv("WELLSIM_MC_MAX_SAMPLES", "50")
    assert mc_limits.check_request(51, 1) is not None


def test_one_run_at_a_time_across_visitors(demo, tmp_path):
    assert mc_limits.acquire(tmp_path, "first")
    assert mc_limits.busy(tmp_path)
    assert not mc_limits.acquire(tmp_path, "second")
    mc_limits.release(tmp_path, "second")  # not the holder: no effect
    assert mc_limits.busy(tmp_path)
    mc_limits.release(tmp_path, "first")
    assert not mc_limits.busy(tmp_path)
    assert mc_limits.acquire(tmp_path, "second")


def test_a_dead_runners_lock_expires(demo, tmp_path):
    assert mc_limits.acquire(tmp_path, "crashed", now=1000.0)
    later = 1000.0 + mc_limits.LOCK_STALE_S + 1
    assert not mc_limits.busy(tmp_path, now=later)
    assert mc_limits.acquire(tmp_path, "next", now=later)


def test_old_runs_are_deleted_and_recent_ones_kept(demo, tmp_path):
    old, new = tmp_path / "old", tmp_path / "new"
    for d in (old, new):
        d.mkdir()
        (d / "result.json").write_text("{}")
    two_days_ago = time.time() - 2 * 86400
    os.utime(old / "result.json", (two_days_ago, two_days_ago))
    assert mc_limits.prune(tmp_path) == ["old"]
    assert new.exists() and not old.exists()


def test_runs_are_not_deleted_outside_demo_mode(monkeypatch, tmp_path):
    monkeypatch.delenv("WELLSIM_PUBLIC_DEMO", raising=False)
    old = tmp_path / "old"
    old.mkdir()
    (old / "result.json").write_text("{}")
    os.utime(old / "result.json", (0, 0))
    assert mc_limits.prune(tmp_path) == []
    assert old.exists()


def test_runner_refuses_an_oversized_run_and_releases_the_lock(demo, tmp_path, examples_dir):
    """The page is not the only way to start a run; the runner checks the caps too,
    and frees the lock however it ends."""
    case = json.loads((examples_dir / "mc_wgr.json").read_text(encoding="utf-8"))
    case["mc"]["n_samples"] = 5000
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    (run_dir / "case.json").write_text(json.dumps(case), encoding="utf-8")
    assert mc_limits.acquire(tmp_path, "k")

    code = mc_runner.main(["mc_runner", str(run_dir / "case.json"), str(run_dir), "1", "k", str(tmp_path)])

    assert code == 1
    assert "at most 200" in (run_dir / "error.txt").read_text(encoding="utf-8")
    assert not mc_limits.busy(tmp_path)
