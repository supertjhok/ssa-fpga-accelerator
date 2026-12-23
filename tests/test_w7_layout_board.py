"""Recheck the saved matched runs without loading a model or connecting to hardware."""
import json
from pathlib import Path

import pytest

from study.w7_layout_board import ALL, EXTRA_SEEDS, GROUPS, compare, previous_winners
from study.w7_partition import PILOT_EVALUATIONS, PILOT_STEPS


def test_layout_comparison():
    path = Path(__file__).parents[1]/"study/results/w7_layout_board.json"
    data = json.loads(path.read_text())
    assert data["path"] == "10G" and data["trajectories"] == 16
    assert [pair["model"] for pair in data["records"]] == list(ALL)
    assert set().union(*GROUPS.values()) == set(ALL)
    winners = previous_winners()
    for pair in data["records"]:
        before, after = pair["before"], pair["after"]
        assert compare(pair["model"], before, after, winners) == pair
        prefix = after["layout"]["pilot"]["prefix"]
        assert prefix["limit"] == PILOT_STEPS
        assert prefix["evaluation_limit"] == PILOT_EVALUATIONS
        assert prefix["stop"] in ("horizon", "steps", "evaluations")
        assert ("prefix" in before["layout"]["pilot"]) == (before["species"] > 2048)
    after["first"]["cache"] = "hit"
    with pytest.raises(ValueError, match="cold layout"):
        compare(pair["model"], before, after, winners)
    for control in data["controls"]:
        assert compare(control["model"], control["before"], control["after"], winners) == control
    extra = data["warm_check"]
    assert compare(extra["model"], extra["before"], extra["after"], winners, seeds=EXTRA_SEEDS) == extra
