"""Offline exact-device ranking. None of these checks launch pilots or devices."""
import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from ssafpga import Preferences
from ssafpga.engines import Problem
from ssafpga.v19_cost import rank
from study.v19_supervisor import competition

HOST = Path(__file__).resolve().parents[1] / "study/results/v19_ports_host.json"
PAIR = ("rssa_cpu", "dm_gpu")


@pytest.fixture
def large():
    return Problem(competition(100_000), 1.)


def test_measured_crossover():
    data = json.loads(HOST.read_text())
    prefs = Preferences(threads=data["threads"], weight=0.)
    for count, n in ((128, 2048), (100_000, 1000), (100_000, 2048), (100_000, 8192)):
        p = Problem(competition(count), 1., times=(.4, 1.))
        calls = {row["engine"]: row["median_s"] for row in data["competition"]
                 if row["n"] == n and row["initial"] == count and row["times"] == list(p.times)}
        choices = rank(p, prefs, PAIR, [n])
        assert choices[0]["engine"] == min(calls, key=calls.get)
        for row in choices:
            assert row["time_s"] == pytest.approx(calls[row["engine"]], rel=.25)
            assert row["feasible"]


def test_cuda_single_setup_and_batch_floor(large):
    def cost(counts, **kw):
        return rank(large, Preferences(), ["dm_gpu"], counts, **kw)[0]

    oneshot = cost([512, 1024])
    cold = cost([512, 1024], persistent=True)
    warm = cost([512, 1024], persistent=True, warm={"dm_gpu"})
    assert cold["calls_s"][0] == cold["calls_s"][1]
    assert cold["time_s"] == pytest.approx(cold["startup_s"] + sum(cold["calls_s"]))
    assert warm["startup_s"] == 0.
    assert warm["time_s"] < cold["time_s"] < oneshot["time_s"]
    assert cold["time_s"] > cost([1536], persistent=True)["time_s"]
    assert cost([8192])["time_s"] > cost([1024])["time_s"]


def test_unknown_feedback_and_warm_gpu(large):
    prefs = Preferences(weight=0.)
    small = Problem(competition(128), 1.)
    assert rank(small, prefs, PAIR, [1000], persistent=True)[0]["engine"] == "rssa_cpu"
    assert rank(small, prefs, PAIR, [1000], persistent=True, warm={"dm_gpu"})[0]["engine"] == "dm_gpu"
    large.network.reactions[0].products[0] = 1  # replenishment invalidates depletion estimate
    rows = rank(large, prefs, PAIR, [8192])
    assert rows[0]["engine"] == "rssa_cpu" and rows[1]["defer"]
    assert rank(large, prefs, PAIR, [8192], events=60000.)[0]["engine"] == "dm_gpu"


def test_top_up_or_rerun(large):
    prefs = Preferences(weight=0.)
    choices = rank(large, prefs, PAIR, {"rssa_cpu": [np.int64(48)], "dm_gpu": [2048]})
    assert choices[0]["engine"] == "rssa_cpu" and choices[0]["batches"] == [48]
    json.dumps(choices, allow_nan=False)
    assert rank(large, prefs, PAIR, [2048])[0]["engine"] == "dm_gpu"
    ready = rank(large, prefs, PAIR, {"rssa_cpu": [2048], "dm_gpu": []}, persistent=True)
    assert ready[0]["time_s"] == ready[0]["energy_j"] == 0.
    assert ready[0]["engine"] == "dm_gpu"
    assert rank(large, prefs, PAIR, {"rssa_cpu": [9]})[0]["engine"] == "rssa_cpu"


def test_constraints_and_busy_power(large):
    prefs = Preferences(weight=0.)
    learned = {"dm_gpu": {"busy_W": 150.}, "rssa_cpu": {"busy_W": 10.}}
    def choose(pref, **kw):
        return rank(large, pref, PAIR, [2048], learned=learned, **kw)[0]
    fast = choose(prefs)
    cheap = choose(replace(prefs, weight=1.))
    assert fast["engine"] == "dm_gpu" and cheap["engine"] == "rssa_cpu"
    assert cheap["energy_j"] == pytest.approx(10 * cheap["time_s"])
    assert choose(replace(prefs, weight=1., energy_basis="gross"))["energy_j"] > cheap["energy_j"]
    deadline = (fast["time_s"] + cheap["time_s"]) / 2
    assert choose(replace(prefs, weight=1., deadline_s=deadline))["engine"] == "dm_gpu"
    assert choose(replace(prefs, energy_j=cheap["energy_j"] + .01))["engine"] == "rssa_cpu"
    no_fit = choose(replace(prefs, deadline_s=deadline, energy_j=100.), extra_s=1., extra_j=101.)
    assert not no_fit["feasible"] and "deadline" in no_fit["why"] and "energy" in no_fit["why"]


def test_price_only_compatible_logs(large):
    prefs = Preferences()
    def cuda(**kwargs):
        r = dict(traj_per_s=500., **kwargs)
        return rank(large, prefs, ["dm_gpu"], [4096], learned={"dm_gpu": {"rate": r}})[0]
    assert cuda(wall_s=20.)["source"].startswith("estimate")  # single-time float32
    assert cuda(wall_s=.01, exact_ir=True)["source"].startswith("estimate")
    assert cuda(wall_s=20., exact_ir=True)["time_s"] > 8.
    logs = {"rssa_cpu": {"rate": dict(traj_per_s=1000., threads=4, events_per_traj=123., wall_s=5.)}}
    cpu = rank(large, prefs, ["rssa_cpu"], [1000], learned=logs)[0]
    assert cpu["events_per_traj"] == 123. and cpu["source"].startswith("estimate")
    fit = rank(large, replace(prefs, threads=4), ["rssa_cpu"], [1000], learned=logs)[0]
    assert fit["time_s"] > 1. and fit["source"].startswith("logged rate")


def test_board_groups_and_image_compatibility(large):
    prefs = Preferences(devices=("board",))
    logs = {"board_b": {"rate": dict(traj_per_s=10., image_id=44, wall_s=5.)}}
    def board(batches, **kw):
        return rank(large, prefs, [*PAIR, "board_b"], batches, events=1., learned=logs, **kw)[0]

    grouped = board([16])
    assert grouped["engine"] == "board_b"
    assert board([11, 5])["time_s"] > grouped["time_s"]
    assert board([16], board_image_id=45)["time_s"] == grouped["time_s"]
    assert board([16], board_image_id=44)["time_s"] >= 1.6
    assert board([16], warm={"board_b"})["startup_s"] == 0.
    assert rank(large, prefs, ["board"], [650], lanes=10)[0]["engine"] == "board"


def test_device_restrictions_and_invalid_schedules(large):
    prefs = Preferences(devices=("cpu",))
    assert rank(large, prefs, ["dm_gpu", "board_b", "mfk_ssa"], [512]) == []
    assert rank(large, prefs, ["ir_ref"], [123])[0]["engine"] == "ir_ref"
    for bad in ([], [0], [1.5], [False], [-1]):
        with pytest.raises(ValueError):
            rank(large, prefs, PAIR, bad)
