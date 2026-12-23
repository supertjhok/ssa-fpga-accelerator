"""Repartitioning can move a boundary but never a reaction."""
from itertools import combinations
import json
from pathlib import Path
from types import SimpleNamespace
import zlib

import pytest

from ssafpga import ddr, images, w7_refine as R


def program(sizes):
    words = [1, sum(sizes), len(sizes), *sizes, 1234, 5678]
    p = ddr.Program(SimpleNamespace(sparse_bounds=True),
                    {"residency": {"weights": sizes}, "pilot": {"mode": "diag"}},
                    list(reversed(range(sum(sizes)))), sizes, words, 0,
                    variant=images.W7_DDR_SPARSE, bounds="sparse")
    p.ticket = zlib.crc32(p.payload)
    return p


def test_windows_optimal_coverage():
    counts = [1, 4, 1, 10, 30, 0, 4, 50]
    sizes = [3000, 1000, 1000, 1200, 1500, 4096, 100, 10]
    for limit in (1, 2, 3, 5):
        pages, mass, pins = R.windows(sizes, counts, limit)
        assert sum(pages) == sum(sizes) and max(pages) <= 4096
        assert sum(mass) == sum(counts) and len(pins) <= limit
        possible = []
        for n in range(len(sizes)):
            for cuts in combinations(range(1, len(sizes)), n):
                edges = (0, *cuts, len(sizes))
                spans = list(zip(edges, edges[1:]))
                if all(sum(sizes[i:j]) <= 4096 for i, j in spans):
                    possible.append(sum(sorted((sum(counts[i:j]) for i,j in spans), reverse=True)[:limit]))
        assert sum(mass[i] for i in pins) == max(possible)


def test_survey_preserves_pins_and_program():
    p = program([4096]*6)
    new = R._survey(p, [3, 1])
    assert new.fixed_pins == (9, 4)
    assert all(new.sizes[i] == 4096 for i in new.fixed_pins)
    assert max(new.sizes[i] for i in range(len(new.sizes)) if i not in new.fixed_pins) == 1024
    assert new.ticket != p.ticket and new.ticket == zlib.crc32(new.payload)
    assert p.fixed_pins == () and p.sizes == [4096]*6
    assert new.order == p.order and new.lane is p.lane
    assert new.words[3+len(new.sizes):] == p.words[3+len(p.sizes):]
    assert new.cache_key is None and not new.rate_request
    with pytest.raises(ValueError):
        R._layout(p, p.sizes, p.sizes, [0, 0])


def test_survey_budget_and_mixed_maps():
    p = program([4096]*8)
    p.plan["pilot"]["expected_events"] = 10000.
    assert not R.survey_worthwhile(p, 16, 2)
    assert R.survey_worthwhile(p, 16, 8)
    p.plan["pilot"]["mode"] = "topology"
    assert not R.survey_worthwhile(p, 16, 8)
    data = R.Counters()
    for pin in (0, 1):
        data.add(dict(selections=[1]*8, scheduler_cycles={"cold": 10},
                      repair_cycles={"launch": 20, "drain": 5}, updates=11, pins=[pin], load_s=.001))
    engine = SimpleNamespace(program=p)
    info = {"upload_s": 0.}
    R.finish(engine, {"action": "survey"}, info, data)
    assert not hasattr(engine, "_refinement")
    assert info["refinement"]["selections"] == [2]*8


def test_cost_gate_and_repair_discount():
    p = program([1024]*8)
    counts = [0, 10, 10, 10, 10, 10, 10, 10]
    def choose(stall, repair, upload=.1, remaining=1):
        return R._choose(p, counts, [0], stall, repair, upload, .012, remaining)
    assert choose(.020, 0)[1]["action"] == "pin"
    assert choose(.020, .1)[1]["action"] == "keep"
    assert choose(.001, 0)[1]["action"] == "keep"
    assert choose(1., 0, remaining=0)[1]["action"] == "keep"
    new, note = choose(.2, .2, remaining=5)
    assert note["action"] == "repartition"
    assert len(new.sizes) < len(p.sizes)
    assert new.order == p.order and new.ticket != p.ticket
    assert sum(new.plan["residency"]["weights"][i] for i in new.fixed_pins) == 70


def test_single_decision_and_no_default_probe():
    p = program([2048]*6)
    e = SimpleNamespace(program=p)
    problem = SimpleNamespace(_session_cache={})
    assert R.begin(e, problem, 16, 1) is None
    assert R.begin(e, object(), 16, 6) is None
    note = R.begin(e, problem, 16, 6)
    assert note["action"] == "survey"
    row = dict(selections=[0, 3, 3, 3, 3, 3], scheduler_cycles={"cold": 10000000},
               repair_cycles={"launch": 100, "drain": 500}, updates=10, pins=[0], load_s=.001)
    info = {"upload_s": .02}
    R.finish(e, note, info, [row, row])
    assert info["refinement"]["updates"] == 20
    assert R.begin(e, problem, 16, 6)["action"] == "pin"
    assert R.begin(e, problem, 16, 6)["action"] == "reuse"


def test_published_pairs():
    from study.w7_refine_board import ALL, SEEDS, compare

    data = json.loads((Path(__file__).parents[1]/"study/results/w7_refine_board.json").read_text())
    assert data["path"] == "10G" and data["trajectories"] == 16
    assert [r["model"] for r in data["records"]] == list(ALL)
    for pair in data["records"] + data.get("preliminary", []):
        a, b = pair["base"], pair["adaptive"]
        assert compare(pair["model"], a, b) == pair
        calls = b["calls"]
        if pair["action"] != "single":
            first, second = [c["refinement"] for c in calls[:2]]
            assert second["remaining"] == len(SEEDS)-1
            assert second["cold_s"] == first["measured_cold_s"]
            assert second["repair_s"] == first["measured_repair_s"]
            assert second["misses"] == calls[0]["misses"]
            assert (second["ticket"] != first["ticket"]) == (pair["action"] == "repartition")
            assert (calls[1]["upload_s"] > 0) == (pair["action"] == "repartition")
            assert all(c["refinement"]["ticket"] == second["ticket"] for c in calls[2:])
    b["calls"][2]["events"] -= 1
    with pytest.raises(ValueError, match="production counters"):
        compare(pair["model"], a, b)
