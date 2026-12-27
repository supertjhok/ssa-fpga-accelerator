"""Times of timeline jobs on the board (ssafpga/job_time.py, stage1/c/job_time.h). No board needed."""
import heapq
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "compiler"), str(ROOT / "stage1"), str(ROOT / "study"), str(ROOT / "tests")]

from ssafpga import config  # noqa: E402
from ssafpga import engines as E  # noqa: E402
from ssafpga import job_time as J  # noqa: E402
from ssafpga import promise as P  # noqa: E402

pytestmark = pytest.mark.skipif(not config.lane_exe().is_file(), reason="lane_a.exe not built")


def reference(t, svc, lanes, per, arm):
    """The same job in plain Python: (end, last turn), in seconds on the ARM's clock."""
    S, deep = 64 * lanes, len(t) // (64 * lanes)
    lat, res, begin = (v * J.HZ for v in (arm.latency, arm.resume, arm.begin))
    used, at, left, busy = [1] * S, [int(t.off[s * deep]) for s in range(S)], [per - 64] * lanes, [0.0] * lanes
    q = [(float(s % 64 + 64 * t.turns[at[s]]), s) for s in range(S)]
    heapq.heapify(q)
    free, last = begin, 0.0
    while q:
        now, s = heapq.heappop(q)
        r, lane, go = at[s], s // 64, now
        at[s] += 1
        last = now
        free = max(free, now + lat) + svc[r] * J.HZ
        if t.kind[r] == J.PAUSE:
            free = max(free, busy[lane])
            go = busy[lane] = s % 64 + 64 * np.ceil((free + res - s % 64) / 64)
        elif t.kind[r] == J.FINAL:
            if left[lane] == 0:
                continue
            left[lane] -= 1
            at[s] = int(t.off[s * deep + used[s]])
            used[s] += 1
        heapq.heappush(q, (go + 64 * float(t.turns[at[s]]), s))
    return (free - begin) / J.HZ, (last - begin) / J.HZ


def synthetic(rng, n, kinds, mean) -> J.Turns:
    kind = np.tile(kinds, n)
    z = np.zeros(len(kind), np.int64)
    # spread enough that no two records arrive together: their order would be arbitrary
    return J.Turns(np.arange(n + 1) * len(kinds), kind, rng.poisson(mean, len(kind)) + 1, z + 2, rng.integers(0, 40, len(kind)), z)


@pytest.mark.parametrize("kinds", [[0], [1, 0], [2, 0], [2, 1, 2, 0]])
@pytest.mark.parametrize("mean", [20, 3000])
def test_job_times_equal_a_plain_event_queue(kinds, mean):
    rng = np.random.default_rng(len(kinds) + mean)
    t = synthetic(rng, 128 * 30, kinds, mean)
    svc = J.service(t, 3)
    got = J.times(t, svc, 2, 200)[0]
    want = reference(t, svc, 2, 200, J.ARM)
    assert got[0] == pytest.approx(want[0], rel=1e-3) and got[1] == pytest.approx(want[1], rel=1e-3)
    if kinds == [0] and mean == 3000:                        # without pauses the ARM's order does not matter
        assert got[0] == pytest.approx(want[0], abs=1e-9)


def test_random_jobs_agree_with_the_model_of_plain_jobs():
    """One record per trajectory: the same distribution as promise.job_times."""
    rng = np.random.default_rng(4)
    ev = rng.poisson(4000, 8000) + rng.integers(0, 2000, 8000)
    z = np.zeros(8000, np.int64)
    pilot = J.Turns(np.arange(8001), z, ev + 1, z, z, z)
    got, why = J.simulate(pilot, 2, (), 4, 100, resamples=40, threads=4)
    want = P.simulate(ev, 4, 100, float(J.service(pilot, 2)[0]), jobs=4000, resamples=40, threads=4)
    assert not why
    for q in (.5, .99):
        assert np.quantile(got, q) - J.ARM_GUARD * 400 * J.service(pilot, 2)[0] + J.ARM.begin == pytest.approx(np.quantile(want, q), rel=.005)


def test_the_c_copy_counts_every_turn():
    from board_energy import division
    p = E.Problem(division(), 5.0, times=(2.5, 5.0))
    t = J.turns(p, 300, 7, threads=4)
    ev = E.LaneC().events(p, 300, 7, threads=4)
    kinds = t.kind.reshape(300, -1)
    assert (kinds == [2, 1, 2, 0]).all()                      # divisions at 2 and 4, output times 2.5 and 5
    stops = t.total() - ev
    assert (stops == t.windows + 1).all()                     # the end of every window but the last, 2.5 and 5
    pauses = t.kind == J.PAUSE
    assert (t.words[pauses] > 0).all() and not t.words[~pauses].any() and (t.divided[pauses] == 2).all()


def test_two_trajectories_of_a_stream_differ_and_keep_their_count():
    from board_energy import division
    p = E.Problem(division(), 3.0)
    one, two = J.turns(p, 64, 7, threads=4), J.turns(p, 64, 7, threads=4, per=2)
    assert len(two) == 128 and (two.total()[::2] == one.total()).all() and (two.total()[1::2] != one.total()).any()
    both = J.Turns.join([one, two])
    assert len(both) == 192 and (both.total() == np.concatenate([one.total(), two.total()])).all()


def test_a_quantile_beyond_the_simulated_jobs_is_not_below_them():
    x = np.random.default_rng(3).gumbel(100, 1, 2500)
    assert J.quantile(x, .99) == np.quantile(x, .99)
    assert x.max() <= J.quantile(x, .9999) < 100 + 2 * 9.2


def test_a_growing_cell_gets_a_calculated_time(tmp_path, monkeypatch):
    from board_energy import division
    from test_promise import IMAGE, book, one
    b = book(tmp_path, monkeypatch, events=34.)
    b.p = E.Problem(division(), 8.0)
    q = b(one("board"))
    assert 2.57e-3 < q.engine_s < 3.0e-3 and "needs 111 earlier board jobs" in q.reason          # 2.57 ms on the board
    job = dict(key="k", first=True, session=False, image=IMAGE, server=5)
    past = [dict(job=job, wall_s=.0025 + .05 + i * 1e-5, engine_s=.0025, values=2, direct=False, windows=b._windows)
            for i in np.random.default_rng(6).permutation(111)]
    b._past = past
    q = b(one("board"))
    assert q.basis == "calculated" and q.overhead_runs == 111 and .053 < q.time_s < .055
    for change in (dict(windows=3), dict(job=dict(job, key="another model"))):
        b._past = [dict(r, **change) for r in past]
        assert b(one("board")).time_s is None
    monkeypatch.setattr(P, "TIMELINE_IMAGES", set())
    assert "has not been checked" in b(one("board")).reason


def test_a_pilot_that_takes_too_long_gives_no_time():
    from growing_board_check import busy
    pilot, why = J.pilot(E.Problem(busy(), 3.0), 200_000, 200_000, .3, 5, 4)
    assert pilot is None and "budget" in why


def test_records_cost_more_when_the_moments_outgrow_the_cache():
    from timeline_timing_check import many
    b, z = E.Board(), np.zeros(1, np.int64)
    rec = J.Turns(np.arange(2), z, z + 1, z, z, z)
    cost = lambda p: 1e6 * J.service(rec, p.N, kb=J.moments_kb(b, p))[0]
    few, many_times = many(8, 20, 4.5, grid=2), many(8, 20, 4.5, grid=40)
    assert J.moments_kb(b, few) == 20 and 185 < J.moments_kb(b, many_times) <= 192       # the server's area
    assert cost(few) == pytest.approx(1.19, abs=.02) and cost(many_times) == pytest.approx(1.27, abs=.03)   # measured


def test_the_record_ring_holds_what_the_lanes_write_in_one_batch():
    """"8 species, dividing, 20 times" once hung: ring full, and the ARM waiting for a stalled lane."""
    from types import SimpleNamespace as N
    tl = lambda gn, pause=True, trigger=None: N(pause=[False, pause], trigger=trigger, GN=gn)
    assert E.ring_log2(9, 18, tl(0)) == E.ring_log2(9, 18, tl(4)) == 20                  # as before
    assert E.ring_log2(9, 18, tl(600, pause=False)) == 20                                # nobody waits
    assert E.ring_log2(9, 18, tl(20, False, (0, 1, True))) == E.ring_log2(9, 18, tl(20)) == 21
    for gn in (10, 20, 80, 613):
        k = E.ring_log2(9, 18, tl(gn))
        assert 2 * 9 * 64 * (gn + 2) * 72 <= 2 ** k <= 1 << 26                            # 64 MB from 0x10000000
