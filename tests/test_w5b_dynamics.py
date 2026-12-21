"""W5b lane lowering, device gating and independent distribution checks."""
import math

import numpy as np
import pytest

from ssafpga import Model, config, engines as E, net
from ssafpga.lane_w5 import I, compile_tl
from ssa_model.lane_a import STATE_PAUSE, LaneConfig, action_blob


def source(a=2., b=3., reset=False):
    rate = I.Program("time", [["c", a], ["t"], ["c", b], ["*"], ["+"]])
    events = [I.Event("reset", {"state": [["n", 0], ["c", 5], [">="]]},
                      [I.Assignment("species", "0", [["c", 0]])])] if reset else []
    m = I.ModelIR("source", ["X"], [0], [I.Reaction("birth", {0: 1}, rate, "cell")],
                  ["cell"], [I.Compartment("cell", 1.)], events=events,
                  observables=[I.Observable("square", [["n", 0], ["n", 0], ["*"]])])
    return E.Problem(Model(None, config.ROOT / "source.xml", m), 2., times=(0., .5, 1., 1.5, 2.))


@pytest.mark.parametrize("a,b,reset", [(2., 3., False), (6., -3., False), (2., 3., True)])
@pytest.mark.skipif(not (config.lane_exe().exists() and (E.STUDY / "hybrid.exe").exists()),
                    reason="build lane_c and hybrid.exe")
def test_forcing_and_reset(a, b, reset):
    # The integrated source is Poisson. A reset on every fifth birth
    # reduces the same count modulo five without changing the intensity.
    p, n = source(a, b, reset), 20000
    t = np.array(p.times)
    lam = a*t + .5*b*t*t
    k = np.arange(96)
    w = np.exp(-lam[:, None]) * lam[:, None]**k / np.array([float(math.factorial(i)) for i in k])
    x = (k % 5 if reset else k).astype(float)
    mean = w @ np.column_stack([x, x*x])
    var = w @ np.column_stack([x*x, x**4]) - mean**2
    assert E.Board().capable(p) is None
    estimates = []
    for engine in (E.LaneC(), E.RssaCpu()):
        assert engine.capable(p) is None
        c = engine.run(p, n, 73, threads=4)
        assert c.mom.n == n
        estimates.append(c.mom.mean)
        assert np.all(np.abs(c.mom.mean - mean.ravel()) <= 5*np.sqrt(var.ravel()/n) + 1e-12)
        assert abs(c.work/n - lam[-1]) < 5*math.sqrt(lam[-1]/n)
    assert np.all(np.abs(estimates[0] - estimates[1]) <= 5*np.sqrt(2*var.ravel()/n) + 1e-12)


def test_threshold_encoding_and_initial_edge():
    p = source(reset=True)
    e = p.ir.events[0]
    e.initial_value = False
    p.ir.x0[0] = 5
    for op, cut, below in ((">=", 5, False), (">", 6, False), ("<", 5, True), ("<=", 6, True)):
        e.trigger["state"][-1] = [op]
        cm, tl, grid = compile_tl(p.ir, p.T, p.times, cfg=LaneConfig(count_bits=17))
        assert tl.trigger == (0, cut, below) and tl.ramp == (0, False)
        assert cm.x0 == ([0] if op in (">=", "<=") else [5])
        assert grid.initial_obs == (25.,) and p.ir.x0 == [5]
        offsets, blob = action_blob(tl)
        assert len(offsets) == STATE_PAUSE + 1 and blob[offsets[STATE_PAUSE]]


@pytest.mark.parametrize("amount,formula", [(True, "X >= 5"), (False, "2 < X")])
def test_sbml_threshold_units(tmp_path, amount, formula):
    from compiler.tests.test_ir import sbml
    path = sbml(tmp_path, [("c", 2, True)], [("X", "c", 0, amount)], [],
                [("r", {}, {"X": 1}, "2 + 3*time", False)], events=[("reset", formula, [("X", "0")])])
    p = E.Problem(Model.load(path), 2.)
    assert E.Board().capable(p) is None
    cm, tl, _ = compile_tl(p.ir, p.T)
    assert tl.ramp == (0, False) and tl.trigger == (0, 5, False) and len(cm.C) == 2


def test_bounds_and_refusals():
    board = E.Board()
    p = source()
    p.ir.reactions.extend(I.Reaction(str(j), {0: 1}, I.MassAction(1., {})) for j in range(15))
    assert board.size(p) == (24, 16)  # the nonzero baseline also needs a channel
    p.ir.reactions *= 2
    assert "one affine" in board.capable(p)
    p = source()
    p.ir.reactions[0].prop.code = [["t"], ["t"], ["*"]]
    assert "affine" in E.LaneC().capable(p)
    assert "nonnegative" in board.capable(source(1., -1.))
    p = source(reset=True)
    p.ir.events[0].assignments[0].code = [["t"]]
    assert "requires time" in board.capable(p)
    p.ir.events[0].trigger["state"][1] = ["c", 2**17]
    assert "17-bit" in board.capable(p)


def test_image_guard(tmp_path, monkeypatch):
    p, board = source(), E.Board()
    monkeypatch.setattr(config, "ROOT", tmp_path)
    image = tmp_path / "stage3/build/img_9x16x16_net"
    image.mkdir(parents=True)
    monkeypatch.setattr(config, "arm_work", lambda: tmp_path)
    elf = tmp_path / "ws/ssajob/build/ssajob.elf"
    elf.parent.mkdir(parents=True)
    elf.touch()
    (image / "ssa_zc706.bit").touch()
    (image / "ssa_zc706_ps7_init.tcl").touch()
    marker = image / "image_id.txt"
    for value in (None, "55A10910", "55A30718", "invalid"):
        if value:
            marker.write_text(value)
        assert board.net_image(p) is None and "revision 3" in board.eligible(p)
        with pytest.raises(RuntimeError, match="compatible"):
            board.run(p, 1, 0)
    marker.write_text("55A30910")
    assert board.net_image(p) == image and board.image_id(p) == 0x55A30910
    marker.write_text("55A10910")
    smaller = image.parent / "img_8x16x16_w5b_net"
    smaller.mkdir()
    (smaller / "ssa_zc706.bit").touch()
    (smaller / "ssa_zc706_ps7_init.tcl").touch()
    (smaller / "image_id.txt").write_text("55A30810")
    assert board.net_image(p) == smaller and board.image_id(p) == 0x55A30810
    assert board.lanes(p) == 8 and board.streams(p) == 512

    class Legacy:
        def info(self):
            return {"image_id": 0x55A10910}
    monkeypatch.setattr(E.Board, "link", Legacy())
    monkeypatch.setattr(E, "foreign_board_tools", lambda: [])
    monkeypatch.setattr(net, "serving", lambda _: True)
    monkeypatch.setattr(net, "bring_up", lambda *args, **kwargs: None)
    with pytest.raises(RuntimeError, match="revision 3"):
        board.run(p, 1, 0)
