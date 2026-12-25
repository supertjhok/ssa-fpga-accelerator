"""The price of a DRAM-backed launch follows the network's own counted work (ssafpga/ddr_cost.py)."""
import json
from pathlib import Path
import subprocess
from types import SimpleNamespace

import pytest

from ssafpga import ddr_cost, engines as E, images, supervise as S
from ssafpga.model import Model

ROOT = Path(__file__).resolve().parents[1]
SPARSE, DENSE = images.W7_DDR_SPARSE, images.W7_DDR_EXT


class Lane:
    """Work proportional to the horizon; horizons beyond `limit` take longer than any budget."""
    def __init__(self, end=1 << 20, limit=1 << 30, selected=(10,)*8192, sparse_bounds=False):
        self.__dict__.update(end=end, limit=limit, selected=list(selected), initial=[1]*100)


def _run(self, slots, seed, *, deferred, timeout):
    if self.end > self.limit:
        raise subprocess.TimeoutExpired("lane_b", timeout)
    k = self.end
    return dict(events=k, candidates=2*k, updates=3*k, update_barriers=k//4, selected=self.selected)


@pytest.fixture
def lane(monkeypatch):
    monkeypatch.setattr(Lane, "run", _run, raising=False)
    monkeypatch.setattr(ddr_cost, "replace", lambda lane, end: Lane(end, lane.limit, lane.selected))
    return Lane


def test_counted_work_sets_the_price(lane):
    k = 1 << 20
    a, _, c, d = ddr_cost.COST_US[DENSE]
    seconds, events = ddr_cost.launch(lane(), None, DENSE)
    assert events == k/16
    assert seconds == pytest.approx((2*a + 3*c + d/4)*k*1e-6 + 100*ddr_cost.HOST_S)


def test_misses_of_planned_and_unplanned_blocks(lane):
    program = SimpleNamespace(sizes=[4096, 4096], residency=lambda slots: dict(pins=[1]))
    planned = ddr_cost._counters(lane(), program, 1, 1)
    assert planned[2] == 40960                                       # the block that is not resident
    many = lane(selected=[1]*(7*4096))
    assert ddr_cost._counters(many, None, 1, 1)[2] == 4*2*4096       # two blocks beyond the five resident ones


@pytest.mark.parametrize("limit", [1 << 17, 1 << 12])
def test_long_jobs_are_extended_from_shorter_horizons(lane, limit):
    full, events = ddr_cost.launch(lane(selected=[1]), None, SPARSE)
    seconds, extended = ddr_cost.launch(lane(limit=limit, selected=[1]), None, SPARSE)
    assert (seconds, extended) == (pytest.approx(full, rel=.01), pytest.approx(events, rel=.01))


def test_no_price_without_costs_or_reference(lane, monkeypatch):
    assert ddr_cost.launch(lane(), None, images.W7_DDR_PIPE) is None

    def missing(*a, **k):
        raise FileNotFoundError
    monkeypatch.setattr(Lane, "run", missing)
    assert ddr_cost.launch(lane(), None, DENSE) is None


def test_costs_reproduce_the_board_runs():
    """Launches of the published networks, without their non-resident proposals (not recorded): at most the
    measured time, and close to it where every block is resident."""
    rows = json.loads((ROOT/"study/results/w7_holdout.json").read_text())["records"]
    for row in rows:
        for key, variant in (("v27", DENSE), ("v28", SPARSE)):
            a, _, c, d = ddr_cost.COST_US[variant]
            for t in row[key]["trials"]:
                run = (a*t["candidates"] + c*t["updates"] + d*t["barriers"])*1e-6
                assert run < 1.3*t["run_s"]
                if row[key]["model"].startswith(("fceri_ji", "gen_")):
                    assert run > .8*t["run_s"], (row[key]["model"], key)


FCERI = ROOT/"third_party/catalyst_models/fceri_gamma2.net"


@pytest.mark.skipif(not FCERI.is_file() or not (ROOT/"stage1/c/lane_b.exe").is_file(),
                    reason="needs the downloaded network and the built C reference")
def test_fceri_is_not_priced_as_bcr(tmp_path, monkeypatch):
    """Measured on the board 2026-12-25: 0.26 s per 16 trajectories. The BCR rate gave 0.016 s."""
    monkeypatch.setattr(S, "LOG", tmp_path/"log.jsonl")
    monkeypatch.setattr(E.BoardB, "probe", lambda *a: True)
    p = E.Problem(Model.load(FCERI), 10.)
    _, rates, _ = S.analyze(p, S.Preferences(n=256, devices=("board",)), [E.BoardB()])
    r = rates["board_b"]
    assert r.source == "counted work" and .13 < 16/r.traj_per_s < .52
    assert 5_000 < r.events_per_traj < 20_000
