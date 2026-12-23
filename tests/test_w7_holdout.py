"""Check the recorded paired board measurements without a board or network download."""
from copy import deepcopy
import json
from pathlib import Path

import pytest

from study.w7_holdout import CASES, summarize
from study.w7_holdout_inputs import SOURCES


def test_paired_measurements():
    data = json.loads((Path(__file__).parents[1]/"study/results/w7_holdout.json").read_text())
    assert data["trajectories"] == 16 and data["path"] == "10G"
    records = data["records"]
    assert len(records) == len(CASES)
    assert {r["auto"]["model"] for r in records} == set(CASES)
    assert {name.removesuffix("_long") for name in CASES} == set(SOURCES)
    for row in records:
        auto = row["auto"]
        assert auto["switched"] == (auto["initial"] != auto["planned"])
        assert auto["copies"] == sum(auto["initial_positive"])
        rebuilt = summarize(auto["model"], auto, row["v27"], row["v28"])
        assert json.loads(json.dumps(rebuilt)) == row
    bad = deepcopy(records[0])
    bad["v27"]["trials"][1]["seed"] += 1
    with pytest.raises(ValueError, match="incomplete"):
        summarize(bad["auto"]["model"], bad["auto"], bad["v27"], bad["v28"])
