from types import SimpleNamespace

import numpy as np
import pytest

from ssafpga import cli, engines, gpp, supervise
from ssafpga.moments import Moments


def test_release_comparison_windows():
    from study.w7_pair import SERIES, audit_window, release
    from ssafpga import images
    assert tuple(map(release, SERIES["guard"])) == (images.W7_DDR_COMPACT, images.W7_DDR_GUARD)
    assert tuple(map(release, SERIES["compact"])) == (images.W7_DDR_WINDOW, images.W7_DDR_COMPACT)
    assert tuple(map(release, SERIES["window"])) == (images.W7_DDR_II2, images.W7_DDR_WINDOW)
    assert tuple(map(release, SERIES["ii2"])) == (images.W7_DDR_BURST, images.W7_DDR_II2)
    assert tuple(map(release, SERIES["quad"])) == (images.W7_DDR_PAIR, images.W7_DDR_QUAD)
    rows = [[k/10, 12., 1., 12.] for k in range(-1, 22)]
    readings = [gpp.Reading(*r) for r in rows]
    trial = dict(gpp.integrate(readings, 0., 2., 10), trace_s_V_A_W=rows, end_to_end_s=2.)
    audit_window(trial)
    audit_window(dict(trial, production_s=2., end_to_end_s=2.3), session=True)
    for bad in (dict(board_W=11.), dict(board_J_per_event=.1), dict(end_to_end_s=2.1),
                dict(board_samples=10), dict(board_coarse=True)):
        with pytest.raises(ValueError):
            audit_window({**trial, **bad})
    with pytest.raises(ValueError, match="session window"):
        audit_window(dict(trial, production_s=1.5), session=True)
    rows[10][3] = 9.
    with pytest.raises(ValueError, match="trace mismatch"):
        audit_window(trial)


def test_w7_rail_windows():
    from study.w7_rails import summarize
    rows = [[k/10, 12., 1., 12.] for k in range(-1, 22)]
    trial = dict(gpp.integrate([gpp.Reading(*r) for r in rows], 0., 2., 10),
                 trace_s_V_A_W=rows, ticks=[0, 2000])
    # Five 1 V, 1 A channels sampled every 20 ms.
    trace = [[i*20, i, 0]+[1]*24 for i in range(100)]
    out = summarize(trial, trace, [0]*12, 1000)
    assert out["VCCINT"]["w"] == 1 and out["total_w"] == 5
    with pytest.raises(ValueError, match="markers"):
        summarize(trial, trace, [0]*12, 900)
    with pytest.raises(ValueError, match="coverage"):
        summarize(trial, trace[:80], [0]*12, 1000)
    trace[20][2] = 1
    with pytest.raises(ValueError, match="coverage"):
        summarize(trial, trace, [0]*12, 1000)


def test_repair_counter_audit():
    from study.w7_pair import audit_repair
    c = dict(launch=253, issue=100, gap=100, edge_wait=2, token_wait=3,
             metadata_wait=48, drain=49, other=11, credit_blocked=22,
             return_idle=208, two_clock_issues=84)
    assert audit_repair(c, 100) == 313
    for changes in (dict(launch=254), dict(edge_wait=1), dict(gap=0, launch=153),
                    dict(two_clock_issues=101), dict(other=-1)):
        with pytest.raises(ValueError):
            audit_repair({**c, **changes}, 100)


def test_window_and_gross_energy():
    rows = [gpp.Reading(t, 12., t, 12*t) for t in (0., 1., 3.)]
    r = gpp.integrate(rows, .5, 2.5, 9)
    assert r["board_gross_J"] == pytest.approx(36.)
    assert r["board_J_per_event"] == pytest.approx(4.)
    assert r["board_A"] == 1.5 and r["board_W"] == 18.
    assert r["board_samples"] == 1 and r["board_max_gap_s"] == 2 and r["board_coarse"]
    assert gpp.integrate(rows, .1, .2, 0)["board_J_per_event"] is None
    for start, end in ((-1, 1), (1, 4), (2, 2)):
        with pytest.raises(ValueError):
            gpp.integrate(rows, start, end, 3)
    with pytest.raises(ValueError):
        gpp.integrate([*rows, rows[-1]], 1, 2, 3)


class Port:
    port = "COM4"

    def __init__(self):
        self.commands = []
        self.closed = False
        self.idn = b"GW INSTEK,GPP-3323,SN:EXAMPLE,V1.17\n"
        self.enabled = b"ON\n"
        self.reading = b"12,1,12\n"

    def write(self, payload):
        assert payload.endswith(b"\r\n")
        self.commands.append(payload.strip())

    def readline(self):
        return {b"*IDN?": self.idn, b":OUTPut1:STATe?": self.enabled,
                b":MEASure1:ALL?": self.reading}[self.commands[-1]]

    def reset_input_buffer(self):
        pass

    def flush(self):
        pass

    def close(self):
        self.closed = True


@pytest.fixture
def usb(monkeypatch):
    port = Port()
    monkeypatch.setattr(gpp, "_connect", lambda name: port)
    monkeypatch.setattr(gpp, "sleep", lambda x: None)
    return port


@pytest.mark.parametrize("field,reply", [("idn", b"OTHER\n"), ("enabled", b"OFF\n"),
                                         ("reading", b""), ("reading", b"12,0,nan\n"),
                                         ("reading", b"12,1,3\n"), ("reading", b"error\n")])
def test_rejected_meter(usb, field, reply):
    setattr(usb, field, reply)
    with pytest.raises(RuntimeError), gpp.GPP3323():
        pytest.fail("unexpected valid reading")
    assert usb.closed
    assert usb.commands[-1] == (b"*IDN?" if field == "idn" else b":SYSTem:LOCal")


def test_background_error(usb):
    with pytest.raises(RuntimeError, match="sampling failed"), gpp.GPP3323() as meter:
        usb.reading = b""
        t = gpp.perf_counter()
        meter.measure(t, t+.2, 13)
    assert usb.closed and usb.commands[-1] == b":SYSTem:LOCal"


def test_supervisor_and_cleanup(monkeypatch, usb):
    p = SimpleNamespace(values=["x"], times=(1.,), name="test", M=1, N=1, features=set(), ir=None)
    rates = {"board_b": supervise.Rate("board_b", "board", 100, .01, None, "test")}
    prof = dict(key="test", values=1, grid=1, eligible=rates, excluded={}, features=[])
    monkeypatch.setattr(engines, "Problem", lambda *a: p)
    monkeypatch.setattr(engines, "ALL", [engines.BoardB])
    monkeypatch.setattr(engines.BoardB, "prepare", lambda *a: None)
    monkeypatch.setattr(supervise, "analyze", lambda *a: (prof, rates, {}))
    monkeypatch.setattr(supervise, "_log", lambda *a: None)
    parts = [Moments.from_samples(np.arange(8.)[:, None]) for _ in range(4)]
    chunk = engines.Chunk("board_b", 32, 1, 0, parts, 123., .01, dict(image_id=1, repair="fpga"))
    monkeypatch.setattr(supervise, "_execute", lambda *a: [chunk])
    prefs = supervise.Preferences(n=32, order=1, metering="off", board_meter="auto")
    supervise.run(None, 1., prefs, plan_only=True)
    assert not usb.commands
    result = supervise.run(None, 1., prefs)
    assert usb.closed and usb.commands[-1] == b":SYSTem:LOCal"
    assert "board_predicted_J" not in result.energy
    assert result.energy["board_J_per_event"] == pytest.approx(12*result.wall_s/123)
    assert "board CH1" in result.report()
    usb.closed = False
    def fail(*args):
        raise RuntimeError("dispatch failed")
    monkeypatch.setattr(supervise, "_execute", fail)
    with pytest.raises(RuntimeError, match="dispatch failed"):
        supervise.run(None, 1., prefs)
    assert usb.closed and usb.commands[-1] == b":SYSTem:LOCal"


def test_cli_port(monkeypatch):
    monkeypatch.setattr(cli, "_load", lambda a: None)
    calls = []
    monkeypatch.setattr(supervise, "run", lambda m, t, p, **kwargs: calls.append(p))
    assert cli.main(["supervise", "example.net", "1", "--plan-only", "--board-meter", "COM4",
                     "--metering", "off"]) == 0
    assert calls[0].board_meter == "COM4" and calls[0].metering == "off"
