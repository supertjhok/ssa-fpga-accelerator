"""Bounded activity selection and the independent fixed-point pilot."""
from dataclasses import replace
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from ssafpga import ddr, engines, images, w7_activity as activity
from bngnet import Network, Reaction
from ssa_model.lane_b import EXE, LaneB


def network(fixed=0., dormant=0.):
    # A -> B, plus a fixed source I and initially empty B -> A.
    reactions = [Reaction(a, b, c, c, str(c)) for a, b, c in [
        ({0: 1}, {1: 1}, 1.), ({2: 1}, {2: 1, 0: 1}, fixed), ({1: 1}, {0: 1}, dormant)]]
    return Network("activity", ["A", "B", "I"], [1000, 0, 1],
                   reactions + [Reaction({}, {}, 0., 0., "0")]*509, {})


def test_padding_override_and_reprice(tmp_path, monkeypatch):
    monkeypatch.setenv("SSA_MODEL_CACHE", str(tmp_path))
    monkeypatch.setattr(activity, "_pilot", lambda *_: pytest.fail("unexpected pilot"))
    nw = network(fixed=1000.)
    profile = activity.classify(nw, 1.)
    assert not profile["population_sparse"] and profile["sparse"]
    assert profile["reason"] == "initial_padding"
    assert (profile["legacy_upper"], profile["sparse_upper"]) == (3100., 2100.)
    assert activity._screen([1000., 0., 1.], nw.reactions)["legacy_upper"] == 3100.
    model = SimpleNamespace(network=nw)
    for status in ("miss", "hit"):
        job = ddr.compile_model(model, 1., variant=images.W7_DDR_SPARSE)
        assert job.cache_status == status and job.policy == "sparse"
    assert replace(job, bounds="legacy").policy == "legacy"
    assert replace(job, variant=images.W7_DDR_EXT).policy == "legacy"
    edit = job.reprice({1: replace(nw.reactions[1], c=1.)})
    assert edit.policy == "legacy" and edit.upper_total == replace(edit).upper_total


def test_dormant_pilot_is_memoized_per_snapshot(monkeypatch):
    nw = network(dormant=10000.)
    problem = engines.Problem(SimpleNamespace(network=nw), 1.)
    problem._execution_metadata = {}
    calls = []

    def pilot(lane):
        calls.append(lane)
        return dict(legacy=dict(events=300, cost_ns=100.), sparse=dict(events=300, cost_ns=40.))

    monkeypatch.setattr(activity, "_pilot", pilot)
    p = problem.ddr_profile
    assert p["reason"] == "pilot" and p["sparse"]
    assert p["classifier_s"] >= p["pilot_s"] >= 0
    board = engines.BoardB()
    board.variant = images.W7_DDR_SPARSE
    assert board.compile(problem).sparse_bounds
    assert len(calls) == 1 and problem.ddr_profile is p
    # A zero rate removes the dormant path on a new snapshot.
    nw.reactions[2] = replace(nw.reactions[2], c=0.)
    assert not engines.Problem(problem.model, 1.).ddr_profile["sparse"]


def test_pilot_failure_and_short_prefix(monkeypatch):
    nw = network(dormant=2000.)
    def missing(_):
        raise FileNotFoundError()
    monkeypatch.setattr(activity, "_pilot", missing)
    p = activity.classify(nw, 1.)
    assert not p["sparse"] and p["reason"] == "pilot_unavailable"
    monkeypatch.setattr(activity, "_pilot", lambda _: dict(legacy=dict(events=0), sparse=dict(events=0)))
    assert activity.classify(nw, 1.)["reason"] == "short_prefix"


def test_margin_and_dormant_threshold(monkeypatch):
    def simulate(legacy_cost):
        def pilot(_):
            return dict(legacy=dict(events=256, cost_ns=legacy_cost),
                        sparse=dict(events=256, cost_ns=100.))
        monkeypatch.setattr(activity, "_pilot", pilot)

    simulate(105.)
    assert activity.classify(network(dormant=1100.), 1.)["reason"] == "population"
    result = activity.classify(network(dormant=1101.), 1.)
    assert result["reason"] == "pilot" and not result["sparse"]
    simulate(106.)
    assert activity.classify(network(dormant=1101.), 1.)["sparse"]


@pytest.mark.skipif(not EXE.is_file(), reason="requires rebuilt lane_b.exe")
def test_prefix_matches_uncapped_reference_and_limits():
    lane = LaneB.compile(network(fixed=1000.), .02)
    for policy, stats in activity._pilot(lane).items():
        ref = replace(lane, sparse_bounds=policy == "sparse").run(16, 90210, deferred=True)
        assert all(ref[k] == stats[k] for k in ("events", "candidates", "updates"))
        assert stats["barriers"] == ref["update_barriers"]
        assert stats["scans"] == sum(n for _, _, n in ref["repair_origins"])
    long = LaneB.compile(network(fixed=1000.), 1000.)
    for stats in activity._pilot(long).values():
        assert stats["events"] == 524288 and stats["candidates"] <= 2097152


def test_activity_board_records():
    from study.w7_activity_board import ALL, previous_winners, summarize
    folder = Path(__file__).parents[1]/"study/results"
    data = json.loads((folder/"w7_activity.json").read_text())
    assert data["trajectories"] == 16 and data["path"] == "10G"
    winners = previous_winners()
    assert set(ALL) - set(winners) == {"fceri_trimer"}
    assert [r["model"] for r in data["records"]] == list(ALL)
    for row in data["records"]:
        name = row["model"]
        for key, value in summarize(row, winners).items():
            assert row[key] == value
        if name in winners:
            assert row["selected"] == winners[name]
        for profile in (row["profile"], row["first_profile"]):
            assert (profile["pilot_s"] > 0) == (name == "gen_Barua2013")
            assert (profile["sparse"] != profile["population_sparse"]) == name.startswith("gen_")
        assert 0 <= row["layout_pilot_s"] <= row["first_total_s"]

    # A planning pilot must not perturb any of the archived production streams.
    by_name = {r["model"]: r for r in data["records"]}
    for archive in ("w7_holdout.json", "w7_classifier.json"):
        for pair in json.loads((folder/archive).read_text())["records"]:
            auto = pair["auto"]
            name = auto["model"] if auto.get("ligand_scale", 1) == 1 else "ligand10"
            row = by_name[name]
            forced = pair["v28" if row["profile"]["sparse"] else "v27"]
            for old, new in zip(forced["trials"], row["warm"], strict=True):
                for key in ("seed", "events", "candidates"):
                    assert old[key] == new[key]
