"""Offline verification of the matched 10G campaigns."""
import json
from pathlib import Path

import pytest

from study.w7_parallel_board import ALL, PASSES, check_pair, totals
from study.w7_compartments import MODELS, check

RESULTS = Path(__file__).resolve().parents[1]/"study"/"results"


def test_parallel_board():
    report = json.loads((RESULTS/"w7_parallel_board.json").read_text())
    assert report["path"] == "10G" and report["trajectories_per_call"] == 16
    for order in PASSES:
        data = report["passes"][order]
        records = data["records"]
        assert sorted(r["model"] for r in records) == sorted(ALL)
        for r in records:
            assert check_pair(r["model"], r["before"], r["after"]) == r
        assert data["primary"] == totals(records)
        assert data["primary"]["parallel"]["adjacent_issues"] > 0
        assert data["primary"]["parallel"]["zero_patches"] > 0
        first = records[0]
        c = first["after"]["calls"][0]
        c["parallel_repair"]["zero_products"] = c["updates"]+1
        with pytest.raises(ValueError, match="parallel counters"):
            check_pair(first["model"], first["before"], first["after"])


def test_compartment_board():
    report = json.loads((RESULTS/"w7_compartments.json").read_text())
    assert report["path"] == "10G"
    assert [pair[0]["model"] for pair in report["records"]] == list(MODELS)
    for pair in report["records"]:
        check(pair)
        for row in pair:
            assert all(len(group["samples"]) == row["trajectories"]
                       for group in row["observables"].values())
