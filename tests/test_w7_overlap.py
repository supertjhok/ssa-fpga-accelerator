"""Replay consistency and verify the committed 10G experiment offline."""
import json
from pathlib import Path

import pytest

from study.w7_overlap_board import ALL, SEEDS, aggregate, compare


def test_overlap_results():
    report = Path(__file__).resolve().parents[1]/"study/results/w7_overlap_board.json"
    data = json.loads(report.read_text())
    assert data["path"] == "10G" and data["seeds"] == list(SEEDS)
    assert data["trajectories_per_call"] == 16
    records = data["records"]
    assert sorted(r["model"] for r in records) == sorted(ALL)
    assert len(data["reverse"]) == 7
    for r in records + data["reverse"]:
        assert compare(r["model"], r["before"], r["after"]) == r
    for arm in ("old", "new"):
        assert aggregate(records, arm) == data["primary"][arm]
    # A corrupted block attribution must not pass even if event totals agree.
    row = records[0]
    row["after"]["calls"][0]["block_profile"]["block_updates"][0] += 1
    with pytest.raises(ValueError, match="block_updates"):
        compare(row["model"], row["before"], row["after"])
