"""W7 integer arithmetic, shared slow path, count access schedule and distributions."""
import math
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from ssa_model.lane_b import EXE, LaneB, MAX_COUNT, compile_channel
from bngnet import Network, Reaction


def rx(lhs, rhs, c=1.):
    return Reaction(lhs, rhs, c, c, str(c))


def model(x, reactions, T=1., frac=40):
    return LaneB.compile(Network("test", [str(i) for i in range(len(x))], x, reactions, {}), T, frac)


compiled = pytest.mark.skipif(not EXE.exists(), reason="python -m ssafpga build-c --lane-b")


@pytest.mark.parametrize("lhs", [{}, {0:1}, {0:2}, {0:3}, {0:4}, {0:2,1:2}, {0:1,1:1,2:1,3:1}])
def test_falling_factorials(lhs):
    r = rx(lhs, {}, .125)
    channel = compile_channel(r, 40)
    for x in ([0]*4, [2]*4, [7,8,9,10]):
        expected = r.c*math.prod(math.comb(x[i], n) for i,n in lhs.items())
        assert channel.propensity(x)/2**40 == pytest.approx(expected, rel=1e-7)


@compiled
@pytest.mark.parametrize("slots", [1, 7, 64])
def test_linear_oracle(slots):
    p = model([6,4,3], [rx({0:3},{1:1},.4), rx({1:1},{0:3}), rx({0:1,1:1},{2:1}, .3),
                        rx({2:1},{0:1,1:1}), rx({2:2,0:2},{},.01)], 2.)
    trace, final = p.reference(slots, 43)
    for banks in (1,2,4):
        result = p.run(slots, 43, banks, trace=True)
        assert result["trace"] == trace and result["final"] == final
        assert result["events"] == sum(result["firings"]) == sum(t[3] for t in trace)
        assert result["events"] < result["candidates"] == len(trace)
        assert result["exits"] and result["updates"] and not result["zero_ticks"]


@compiled
def test_array_stream_offsets():
    p = model([9, 0], [rx({0:1}, {1:1}, .8), rx({1:1}, {0:1}, .2)])
    groups = []
    for first in (0, 64, 128, 192):
        run = p.run(seed=73, first=first, deferred=True)
        _, expected = p.reference(64, 73, first=first, deferred=True)
        assert run["final"] == expected and expected not in groups
        groups.append(expected)
    with pytest.raises(ValueError, match="range"):
        p.run(first=2**64-63)


@compiled
def test_absorption_and_ports():
    rare = model([0], [rx({}, {0:1}, 2.**-20)])
    trace, final = rare.reference(64, 73)
    assert not trace and rare.run(seed=73)["final"] == final
    frozen = model([2], [rx({0:4},{})]).run()
    assert frozen["final"] == [[2]]*64 and frozen["candidates"] == 0
    p = model([30,30,30,30], [rx({0:1,1:1},{2:1,3:1},.01), rx({2:1,3:1},{0:1,1:1},.01)])
    a, b = p.run(banks=1), p.run(banks=4)
    assert a["final"] == b["final"] and a["firings"] == b["firings"]
    assert a["bank_stalls"] > b["bank_stalls"]
    assert a["count_reads"] == 4*a["candidates"]
    assert all(sum(row)==120 for row in b["final"])


@compiled
def test_order_three_survival():
    # One possible firing, initially exactly one triple. Survival = exp(-T).
    p = model([3], [rx({0:3},{})])
    n = 64*32
    rows = [row[0] for seed in range(32) for row in p.run(seed=seed)["final"]]
    assert set(rows) == {0,3}
    q = math.exp(-1.)
    assert abs(rows.count(3)-n*q) < 5*math.sqrt(n*q*(1-q))


def test_reject_out_of_range():
    with pytest.raises(ValueError, match="four"):
        model([0], [rx({0:5},{})])
    with pytest.raises(ValueError, match="addresses"):
        model([0]*5, [rx({0:1},{1:1,2:1,3:1,4:1})])
    with pytest.raises(OverflowError):
        model([1], [rx({0:1},{},1e-17)])
    with pytest.raises(ValueError, match="24 bits"):
        model([MAX_COUNT+1], [rx({}, {0:1})])


@compiled
def test_runtime_guardrails():
    with pytest.raises(RuntimeError, match="count overflow"):
        model([MAX_COUNT], [rx({}, {0:1},100.)]).run()
    with pytest.raises(RuntimeError, match="bound sum overflow"):
        model([1], [rx({}, {0:1}, 2.**23)]*2).run()


@compiled
@pytest.mark.parametrize("slots", [1, 7, 64])
def test_deferred_bounds(slots):
    lane = model([6, 4, 3, 2], [rx({0:2, 1:2}, {2:1, 3:1}, .03),
                              rx({2:1, 3:1}, {0:2, 1:2}, .3), rx({}, {2:1}, 1.5)], 2.)
    pauses, scans = [], []

    def pause(lo, hi, dirty, t):
        pauses.append(len(dirty))
        scans.append(len({i for row in dirty.values() for i in row}))

    trace, final = lane.reference(slots, 73, deferred=True, on_pause=pause)
    r = lane.run(slots, 73, trace=True, deferred=True)
    assert r["trace"] == trace and r["final"] == final
    assert r["update_barriers"] == len(pauses) > 0
    assert sum(n for _, _, n in r["repair_origins"]) == sum(scans)
    for j, i, n in r["repair_origins"]:
        assert i in dict(lane.channels[j].changes) and 0 < n <= r["firings"][j]
    assert r["selected"] == [sum(j == k for _, _, j, _ in trace) for k in range(3)]
    if slots == 64:
        assert max(pauses) > 1


def test_integrated_descriptor():
    lane = model([1]*512, [rx({511:3, 276:1}, {365:1, 423:1}, .01)])
    descriptor = sum(w << (i*32) for i, w in enumerate(lane.descriptor_words()))
    assert [(descriptor >> (9*i)) & 511 for i in range(4)] == [276, 365, 423, 511]
    assert [(descriptor >> (36+8*i)) & 255 for i in range(4)] == [255, 1, 1, 253]
    assert [(descriptor >> (68+3*i)) & 7 for i in range(4)] == [0, 3, 3, 3]
    assert [(descriptor >> (80+2*i)) & 3 for i in range(4)] == [0, 0, 1, 2]
    for p in (model([0]*513, [rx({}, {})]), model([0], [rx({}, {})]*4097)):
        with pytest.raises(ValueError, match="integrated lane"):
            list(p.descriptor_words())
