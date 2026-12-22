"""Production stopping and validated mixed MFK–SSA through the supervisor."""
from pathlib import Path

import numpy as np
import pytest

from ssafpga import ForwardModel, Model, Preferences, StopRule, run, supervise
from ssafpga import engines as E
from ssafpga.moments import Moments

DECAY = Path(__file__).resolve().parents[1] / "stage1/tests/models/decay.net"


@pytest.fixture(autouse=True)
def isolated(tmp_path, monkeypatch):
    monkeypatch.setattr(supervise, "LOG", tmp_path / "log.jsonl")


def test_bounded_grid_and_seeds(monkeypatch):
    monkeypatch.setattr(supervise, "_pilot", lambda *a, **kw: pytest.fail("unbudgeted pilot"))
    prefs = Preferences(n=8192, threads=2, order=2, stopping=StopRule(.3), metering="off")
    model = Model.load(DECAY)
    def simulate():
        return run(model, 1., prefs, times=(.3, 1.), verbose=False, seed=23)

    r = simulate()
    stop = r.profile["stopping"]
    assert stop["status"] == "reached" and stop["max_error"] <= .3
    assert stop["looks"][-2]["max_error"] > .3
    assert r.n < prefs.n and sum(c["n"] for c in r.chunks) == r.n
    assert len({c["seed"] for c in r.chunks}) == len(stop["looks"])
    truth = 8 * np.exp(-np.array(r.times))
    assert np.all((stop["lower"] <= truth) & (truth <= stop["upper"]))
    assert "simultaneous" in r.report()
    np.testing.assert_array_equal(r.stats["mean"], simulate().stats["mean"])


def test_rare_zero_still_unresolved():
    # The cap is deliberately off the doubling schedule.
    prefs = Preferences(n=75, threads=1, stopping=StopRule(.001, batch=32), metering="off")
    r = run(Model.load(DECAY), 100., prefs, verbose=False)
    d = r.profile["stopping"]
    assert d["targets"] == [32, 64, 75] and r.n == 75
    assert d["status"] == "unresolved" and "trajectory cap" in r.report()
    assert r.stats["mean"][0] == 0 and d["upper"][0] > .001


@pytest.mark.parametrize("args", [dict(atol=0), dict(atol=np.nan), dict(atol=1, confidence=1),
                                  dict(atol=1, batch=1), dict(atol=1, bounds=(0, np.inf))])
def test_rule_rejects(args):
    with pytest.raises(ValueError):
        StopRule(**args)


def test_support_and_sequential_contract(tmp_path):
    src = tmp_path / "open.net"
    src.write_text(DECAY.read_text().replace("1 1 0 g", "1 0 1 g"))
    with pytest.raises(ValueError, match="bounds"):
        run(Model.load(src), 1., Preferences(n=100, stopping=StopRule(1)), plan_only=True)
    for extra in (dict(n=None), dict(n=20, accuracy=.2), dict(n=20, precision=.2)):
        with pytest.raises(ValueError):
            run(Model.load(DECAY), 1., Preferences(stopping=StopRule(1), **extra), plan_only=True)
    rule = StopRule(.1, bounds=(0, 1))
    d = rule.design(E.Problem(Model.load(DECAY), 1.), ["A()"], 2)
    with pytest.raises(ValueError, match="unexpected"):
        rule.observe(d, Moments.from_samples([1.]))
    with pytest.raises(ValueError, match="inconsistent"):
        rule.observe(d, Moments.from_samples([0., 2.]))


def test_both_decisions_for_mixed_system(tmp_path):
    path = tmp_path / "competition.net"
    path.write_text("""begin parameters
1 k 1
2 d 0.0005
end parameters
begin species
1 A 128
2 B 0
3 C 0
end species
begin reactions
1 1 2 k
2 1,1 3 d
end reactions
""")
    # The forward model exposes each candidate to the ordinary supervisor.
    f = ForwardModel(path, ["k"], [.4, 1], ["A", "B"])
    for n, accuracy, expected in [(512, .9, "pass"), (64, .001, "unresolved")]:
        prefs = Preferences(n=n, accuracy=accuracy, mfk_ssa=True, threads=2, order=2,
                            metering="off", pilot_s=.3, outputs=f.outputs)
        r = run(f.model_at([1.]), 1., prefs, seed=23, times=f.times, verbose=False)
        assert r.n == n and r.bias_check["status"] == expected
        assert r.profile["mfk_ssa"][0]["mixed_steps"] and r.profile["mfk_ssa"][0]["repartitions"]
        assert r.bias_check["check_chunks"][0]["seed"] != r.profile["mfk_ssa"][0]["seed"]
        assert len(r.bias_check["decisions"]["mean"]) == 4
        assert "repartitions" in r.report()
        if expected == "pass":
            assert set(r.provenance["engines"]) == {"mfk_ssa"}
        else:
            assert r.bias_check["fallback_used"]
            assert all(e["exact"] for e in r.provenance["engines"].values())
