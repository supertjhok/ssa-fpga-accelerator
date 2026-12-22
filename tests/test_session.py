"""Host latency regression tests, independent of any board or energy counter."""
import asyncio
import sys
from types import SimpleNamespace

import pytest

from ssafpga import Model, Preferences, Session, engines as E, supervise as S


def test_power_baseline_lifetime(monkeypatch):
    clock = [0.]

    class Counter:
        def joules(self):
            return clock[0]*12.

    def unavailable():
        raise RuntimeError

    def sleep(seconds):
        clock[0] += seconds

    monkeypatch.setattr(S, "time", SimpleNamespace(monotonic=lambda: clock[0],
                                                  perf_counter=lambda: clock[0], sleep=sleep))
    monkeypatch.setattr(S._Meter, "_baseline", None)
    sensors = SimpleNamespace(Rapl=Counter, Nvml=unavailable)
    monkeypatch.setitem(sys.modules, "energy", sensors)
    assert S._Meter().source == "fresh"
    m = S._Meter()
    assert m.source == "cached" and clock[0] == 1.5
    m.start()
    sleep(2)
    assert m.stop() == dict(cpu_idle_W=12., cpu_gross_J=24., cpu_net_J=0.)
    assert S._Meter().age_s == 2.
    sleep(58)
    assert S._Meter().source == "fresh"
    sensors.Nvml = Counter
    assert S._Meter().source == "fresh"
    assert S._Meter(policy="fresh").source == "fresh"
    disabled = S._Meter(policy="off")
    disabled.start()
    assert disabled.stop() == {} and clock[0] == 66.


def test_private_snapshot_and_rate_key(tmp_path):
    path = tmp_path/"snap.net"
    path.write_text("begin species\n1 A 6\nend species\nbegin reactions\n1 1,1,1 0 1.0\nend reactions\n")
    model = Model.load(path)
    expected = S._key(E.Problem(model, 1.))
    assert model.features == {"mass_action", "order3"} and model.max_order == 3
    assert "ir" not in vars(model)
    assert model.features == model.ir.features
    session = Session(model, 1., Preferences(n=16))
    model.network.reactions[0].c = 2.
    assert S._key(E.Problem(model, 1.)) != expected
    assert S._key(session._problem) == expected == S._key(E.Problem(Model.load(path), 1.))


def test_session_refreshes_estimates(monkeypatch, tmp_path):
    path = tmp_path/"decay.net"
    path.write_text("begin species\n1 A 6\nend species\nbegin reactions\n1 1 0 1.0\nend reactions\n")
    calls = []
    monkeypatch.setattr(S, "_mfk_isolated",
                        lambda *a: calls.append("pilot") or dict(success=True, events=6.))
    monkeypatch.setattr(S, "_learned", lambda key: calls.append("rates") or {})
    monkeypatch.setattr(E, "ALL", [E.RssaCpu])
    monkeypatch.setattr(E.RssaCpu, "eligible", lambda *a: None)
    monkeypatch.setattr(S, "_pilot", lambda *a, **kw: (None, []))
    prefs = Preferences(devices=("cpu",), n=16, threads=1)
    session = Session(path, 1., prefs)
    prefs.n = 128
    a = session.run(plan_only=True)
    b = asyncio.run(session.run_async(123, plan_only=True))
    assert a.plan.n == b.plan.n == 16
    assert a.profile["mfk_events_per_traj"] == b.profile["mfk_events_per_traj"] == 6.
    assert calls.count("pilot") == 1 and calls.count("rates") >= 2
    with pytest.raises(ValueError, match="metering"):
        Session(path, 1., Preferences(metering="invalid")).run(plan_only=True)
