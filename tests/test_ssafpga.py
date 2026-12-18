"""The ssafpga API and CLI (fast; needs stage1/c/lane_a.exe and stage0/test_models.py run once)."""
import json
import math
import subprocess
import sys
from pathlib import Path

import pytest

from ssafpga import IMAGES, Model, config, simulate, trajectories
from ssafpga.cli import main

ROOT = Path(__file__).resolve().parents[1]
VILAR = ROOT / "stage0" / "models" / "vilar_oscillator.net"
CHAIN = ROOT / "stage1" / "tests" / "models" / "chain15.net"
TESTS = ROOT / "third_party" / "converted" / "tests"
need_exe = pytest.mark.skipif(not config.lane_exe().exists(), reason="build stage1/c/lane_a.exe first")
need_tests = pytest.mark.skipif(not (TESTS / "exact.json").exists(), reason="run stage0/test_models.py first")


def test_model_info():
    m = Model.load(VILAR)
    assert (m.n_species, m.n_reactions, m.max_order) == (9, 16, 2)
    assert m.lane_size == (16, 16) and m.image == "img_9x16x16_net"
    assert Model.load(CHAIN).lane_size == (32, 16)
    assert set(IMAGES) == {(16, 16), (24, 16), (32, 16)}
    r = m.reactions[0]
    assert r.reactants == {"DA()": 1, "A()": 1} and r.products == {"DAp()": 1}
    assert r.change == {"A()": -1, "DA()": -1, "DAp()": 1}


def test_sbml_round_trip(tmp_path):
    m = Model.load(VILAR)
    m2 = Model.load(m.to_sbml(tmp_path / "v.xml"))
    assert (m2.n_species, m2.n_reactions) == (m.n_species, m.n_reactions)
    assert sorted(r.c for r in m2.reactions) == pytest.approx(sorted(r.c for r in m.reactions))


@need_exe
@need_tests
def test_simulate_matches_exact():
    exact = json.loads((TESTS / "exact.json").read_text())["dimerisation"]
    e = simulate(TESTS / "dimerisation.net", T=10, n=20000, threads=4)
    for i, s in enumerate(["A()", "B()"]):
        z = (e.mean[s] - exact["mean"][i]) / math.sqrt(exact["var"][i] / e.trajectories)
        assert abs(z) < 5, (s, z)
    assert not any(e.flags.values())


@need_exe
@need_tests
def test_trajectories_agree_with_moments():
    """traj and moments modes run the same streams: the end states give the same mean."""
    tr = trajectories(TESTS / "dimerisation.net", T=10, n=500, seed=3, first=100)
    e = simulate(TESTS / "dimerisation.net", T=10, n=500, seed=3, first=100)
    assert [t.index for t in tr] == list(range(100, 600))
    assert sum(t.counts["A()"] for t in tr) / 500 == pytest.approx(e.mean["A()"])
    assert all(t.t_last <= 10 for t in tr)


@need_exe
def test_cli(capsys, tmp_path):
    assert main(["info", str(VILAR)]) == 0
    assert "img_9x16x16_net" in capsys.readouterr().out
    assert main(["simulate", str(VILAR), "5", "-n", "64", "--json"]) == 0
    assert json.loads(capsys.readouterr().out)["trajectories"] == 64
    assert main(["simulate", str(VILAR), "5", "-n", "8", "--traj", str(tmp_path / "t.csv")]) == 0
    assert len((tmp_path / "t.csv").read_text().splitlines()) == 9
    assert main(["simulate", str(tmp_path / "missing.net"), "1"]) == 2


def test_module_entry_point():
    r = subprocess.run([sys.executable, "-m", "ssafpga", "--help"], capture_output=True, text=True, cwd=ROOT)
    assert r.returncode == 0 and "simulate" in r.stdout
