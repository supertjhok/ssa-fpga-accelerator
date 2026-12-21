"""Timeline observables on the C mirror and in the ARM's packed-record code."""
import shutil
import subprocess
import sys

import numpy as np
import pytest

from ssafpga import Model, config, net, supervise as S
from ssafpga import engines as E
from ssafpga.lane_w5 import I, compile_tl
from ssa_model.lane_a import PAUSE, LaneConfig, observable_blob, run_sequence_tl

sys.path.insert(0, str(config.ROOT / "stage2"))
import host  # noqa: E402


def problem():
    # Conservation couples the counts. E[AB] differs from E[A] E[B].
    m = I.ModelIR("pair", ["A", "B"], [8, 0],
                  [I.Reaction("move", {0: -1, 1: 1}, I.MassAction(0.75, {0: 1}), "cell")],
                  ["cell"] * 2, [I.Compartment("cell", 2.0)], parameters={"k": 0.25},
                  events=[I.Event("init", {"time": 0}, [I.Assignment("species", "0", [["c", 12]])]),
                          I.Event("reset", {"time": 1}, [I.Assignment("species", "1", [["c", 3]])])],
                  observables=[I.Observable("AB", [["n", 0], ["n", 1], ["*"]]),
                               I.Observable("signed", [["n", 1], ["n", 0], ["-"], ["p", "k"], ["*"]])])
    return E.Problem(Model(None, config.ROOT / "pair.xml", m), 2., times=(0., 1., 2.))


@pytest.mark.skipif(not config.lane_exe().exists(), reason="build lane_c first")
def test_joint_grid_moments(monkeypatch, tmp_path):
    p, cfg = problem(), LaneConfig(count_bits=17)
    cm, tl, _ = compile_tl(p.ir, p.T, p.times, cfg=cfg)
    samples = []
    for i in range(64):
        row = []
        for a, b in [p.ir.x0] + [r.x for r in run_sequence_tl(cm, cfg, tl, p.T, 1, 17, i) if r.kind != PAUSE]:
            row.extend([a, b, a*b, (b-a)/4])
        samples.append(row)
    expected = E.Moments.from_samples(np.array(samples, dtype=float))
    assert E.LaneC().capable(p) is None and E.Board().capable(p) is None
    result = E.LaneC().run(p, 64, 17, threads=2).mom
    for key in ("mean", "M2", "M3", "M4"):
        np.testing.assert_allclose(getattr(result, key), getattr(expected, key), atol=1e-9)
    assert result.mean[5] == 3 and result.mean[3] == -2
    monkeypatch.setattr(S, "LOG", tmp_path / "supervise.jsonl")
    monkeypatch.setattr(E, "ALL", [E.LaneC])
    r = S.run(p.model, p.T, S.Preferences(n=64, threads=1, pilot_s=.2, outputs=("signed", "AB")),
              times=p.times, verbose=False)
    assert r.species == ["signed", "AB"] and r.n == 64
    assert "observables" in r.provenance["engines"]["lane_c"]["features"]


def test_refusals_and_capacity():
    p = problem()
    assert E.Board().tl_batches(p) == min(E.BATCHES, E.Board.MOM_W // (10 * 2 * 4))
    for code in ([["t"]], [["n", 0], ["sin"]], [["n", 0]] * 65 + [["and", 65]], [["n", 2]]):
        p.ir.observables[0].code = code
        for engine in (E.LaneC(), E.Board()):
            assert "observable AB" in engine.capable(p)
    p.ir.observables[0].code = [["p", "k"]]
    p.ir.events[1].assignments.append(I.Assignment("parameter", "k", [["c", 1]]))
    assert "observable AB" in E.Board().capable(p)
    p = problem()
    p.times = tuple(np.linspace(0, 2, 201))
    assert "moment memory" in E.Board().capable(p)


def test_wire_format_and_version(monkeypatch):
    p = problem()
    _, tl, _ = compile_tl(p.ir, p.T, p.times)
    obs = observable_blob(tl)
    def encode(program):
        prog = host.Program()
        prog.arm_tl_drain(1, 18, 2, 1, 7, [0], [0xffffffff], [], program)
        return net.encode(prog.ops)
    old, new = encode([]), encode(obs)
    assert old[:5] == [10, 1, 18, 2, 1] and new[:5] == [10, 1, 18, 4, 1]
    assert new[4:] == old[4:] + [len(obs), *obs]
    class Old:
        def words(self, addr, n):
            assert (addr, n) == (net.A_VERSION, 1)
            return [4]
    monkeypatch.setattr(E.Board, "link", Old())
    with pytest.raises(RuntimeError, match="version 5"):
        E.Board()._run_tl(p, 1, 0, 1, 1, host.Geometry(16, 16), 1, False, 0)


def test_arm_fold_packed_records(tmp_path):
    """Compile the same header as ssajob, exercise cross-word counts and every moment."""
    env = config.tool_env()
    gcc = shutil.which("gcc", path=env["PATH"])
    if not gcc:
        pytest.skip("gcc unavailable")
    p = problem()
    _, tl, _ = compile_tl(p.ir, p.T, p.times)
    blob = observable_blob(tl)
    source = tmp_path / "packed.c"
    source.write_text("""
#include "ssa_w5.h"
#include <stdio.h>
int main(void) {
    uint32_t obs[] = {""" + ",".join(map(str, blob)) + """};
    uint32_t words = sizeof obs / sizeof *obs;
    double m[20] = {0}, accurate[20] = {0}, residual[4] = {0};
    if (!w5_obs_valid(obs, words, 2) || w5_obs_valid(obs, words - 1, 2)
        || w5_obs_valid(obs, words, 1)) return 1;
    uint32_t a, b;
    while (scanf("%u%u", &a, &b) == 2) {
        uint32_t w[] = {0, a | (b << 17), b >> 15, 0};
        if (!w5_fold_record(m, w, 2, 17, obs)) return 2;
        if (!w5_fold_record_compensated(accurate, w, 2, 17, obs, residual)) return 3;
    }
    for (int i = 0; i < 20; ++i) printf("%.17g ", m[i]);
    for (int i = 0; i < 20; ++i) printf("%.17g ", accurate[i]);
    obs[2] = 4;
    return w5_obs_valid(obs, words, 2);
}
""")
    exe = tmp_path / "packed.exe"
    subprocess.run([gcc, "-O2", "-I", str(config.ROOT / "include"), str(source), "-lm", "-o", str(exe)],
                   env=env, check=True)
    rows = [(4, 7), (2, 100000), (90000, 13), (5, 0)]
    data = "".join(f"{a} {b}\n" for a, b in rows)
    out = subprocess.check_output([str(exe)], input=data, text=True, env=env)
    samples = np.array([[a, b, a*b, (b-a)/4] for a, b in rows])
    m = E.Moments.from_samples(samples)
    for got in np.fromstring(out, sep=" ").reshape(2, 4, 5):
        np.testing.assert_allclose(got, np.column_stack([np.full(4, m.n), m.mean, m.M2, m.M3, m.M4]))

    # Tiny fluctuations around a large mean. The product's central
    # moments are exactly those of the count scaled by powers of 65537.
    delta = np.random.default_rng(73).integers(-1, 2, 4096)
    data = "".join(f"65537 {65535 + d}\n" for d in delta)
    out = subprocess.check_output([str(exe)], input=data, text=True, env=env)
    got = np.fromstring(out, sep=" ").reshape(2, 4, 5)[1]
    ref = E.Moments.from_samples(delta)
    for k, expected in enumerate((ref.M2[0], ref.M3[0], ref.M4[0]), 2):
        np.testing.assert_allclose([got[1, k], got[2, k]/65537.**k], expected, rtol=1e-11)


def test_board_result_layout(monkeypatch):
    p = problem()
    class Server:
        def words(self, addr, n):
            return [5]
    monkeypatch.setattr(E.Board, "link", Server())
    rows = np.zeros((E.BATCHES, 8, 5))
    rows[0, :, 0] = 65
    rows[0, :, 1] = [4, 3, 12, -.25, 2, 5, 10, .75]

    def job(link, words, **kw):
        assert kw["nsp"] == 2 and kw["nval"] == 8 and kw["batches"] == E.BATCHES
        assert [10, 1, host.Geometry(16, 16).rec_words, 4, 1] in [words[i:i+5] for i in range(len(words))]
        return net.JobResult(net.ST_DONE, 130, 0, 300, .1, .2, .3, [], rows)
    monkeypatch.setattr(net, "run_job", job)
    args = (p, 1, 0, 1, 1, host.Geometry(16, 16), 1, False, 0)
    c = E.Board()._run_tl(*args)
    assert c.n == 65 and c.work == 300
    np.testing.assert_array_equal(c.mom.mean, [8, 0, 0, -2, *rows[0, :, 1]])
    rows[0, 3, 0] -= 1
    with pytest.raises(RuntimeError, match="incomplete"):
        E.Board()._run_tl(*args)


def test_cold_board_plan_uses_timeline_geometry(monkeypatch, tmp_path):
    p, board = problem(), E.Board()
    monkeypatch.setattr(S, "LOG", tmp_path / "empty.jsonl")
    monkeypatch.setattr(board, "eligible", lambda p: None)
    monkeypatch.setattr(board, "probe", lambda p: False)
    monkeypatch.setattr(board, "net_image", lambda p: tmp_path)
    def pilot(engine, *args):
        assert engine.name == "lane_c"
        return S.Rate("lane_c", "cpu", 100., .1, 10., "pilot"), []
    monkeypatch.setattr(S, "_pilot", pilot)
    prof, rates, _ = S.analyze(p, S.Preferences(), [E.LaneC(), board])
    assert prof["lane_size"] == (16, 16)
    assert rates["board"].traj_per_s == pytest.approx(board.drain_rate(p) / 2)
