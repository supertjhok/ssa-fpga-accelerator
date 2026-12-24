"""Check image pairing, hardware counters and reproducibility of W7 v40."""
import json

import pytest

from ssafpga import ddr, images
from study.w7_restore_board import RESULTS, audit


def test_rapid_images():
    assert images.identify(0x55CE0101, 40) == images.W7_DDR_RAPID
    assert images.identify(0x55CD0101, 39) == images.W7_DDR_RESTORE
    assert images.identify(0x55CE0101, 39) is None
    assert images.identify(0x55CD0101, 40) is None


def test_speculative_line_limit():
    # An unchanged upper can discard a full four-bank prefetch.
    assert ddr.edge_read_limit(images.W7_DDR_RAPID, 1, 0) == 4
    assert ddr.edge_read_limit(images.W7_DDR_RAPID, 2, 48) == 11
    assert ddr.edge_read_limit(images.W7_DDR_RESTORE, 1, 0) == 0
    assert ddr.edge_read_limit(images.W7_DDR_RESTORE, 2, 48) == 48


def test_rapid_board_results():
    boot = json.loads((RESULTS / "w7_rapid_bringup.json").read_text())
    assert boot["loaded"] and boot["first_fault"] is None
    assert boot["server"] == 40 and boot["image_id"] == "55CE0101"
    capacity = boot["capacity_checks"]["runs"]
    assert capacity and all(r["checked"] == 65536 for r in capacity)
    assert boot["calibration_checks"]["runs"][-1]["warm_tables"] is False
    data = json.loads((RESULTS / "w7_rapid_board.json").read_text())
    assert data["transport"] == boot["transport"] == "10G UDP"
    records = data["records"]
    assert data["summary"] == audit(records, 39)
    row = records["40"][0]["models"]["fceri_gamma2"]["repeat"]
    row["repair_cycles"]["issue"] += 1
    with pytest.raises(ValueError, match="hardware counters"):
        audit(records, 39)
    row["repair_cycles"]["issue"] -= 1
    row["work"]["patches"] += 1
    with pytest.raises(ValueError, match="different proposal or repair work"):
        audit(records, 39)
