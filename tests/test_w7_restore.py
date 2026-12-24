"""v39 wire format and validation of recorded ZC706 ensembles."""
import json

import pytest

from ssafpga import ddr, images, net
from study.w7_restore_board import OUTPUT, RESULTS, audit


def test_restore_counters():
    assert images.identify(0x55CD0101,39)==images.W7_DDR_RESTORE
    assert images.identify(0x55CD0101,38) is None
    assert images.identify(0x55CC0101,38)==images.W7_DDR_OFFSET
    limit = [16*4096,4096,127+5*4095,5*4096]
    assert list(ddr.restore_counts(limit,4096,16).values())==limit
    for i in range(4):
        invalid = limit.copy()
        invalid[i]+=1
        with pytest.raises(net.NetError,match="restoration counters"):
            ddr.restore_counts(invalid,4096,16)


def test_restore_board_results():
    boot = json.loads((RESULTS/"w7_restore_bringup.json").read_text())
    assert boot["loaded"] and boot["first_fault"] is None
    assert boot["server"]==39 and boot["image_id"]=="55CD0101"
    assert all(r["checked"]==65536 for r in boot["capacity_checks"]["runs"])
    assert boot["calibration_checks"]["runs"][-1]["warm_tables"] is False
    data = json.loads(OUTPUT.read_text())
    assert data["transport"]==boot["transport"]=="10G UDP"
    records = data["records"]
    assert data["summary"]==audit(records)
    for name in ("egfr_net","fceri_gamma2"):
        repeat = data["summary"][name]["repeat"]
        for field in ("restored","population_writes","setup_bytes"):
            assert repeat["39"][field]<repeat["38"][field]
    calls = records["39"][0]["models"]["fceri_gamma2"]["repeat"]["calls"]
    assert any(c["reused_list"] for c in calls)
    calls[-1]["population_writes"]+=1
    with pytest.raises(ValueError,match="population restoration"):
        audit(records)
