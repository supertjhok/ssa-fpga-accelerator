"""Addressed PL DDR traffic on programmable W7 images."""
import json

import pytest

from ssafpga import images, w7_envelope, w7_groups
from study.w7_offset_board import RESULTS, audit, expected_lines
from study.w7_volume_board import case


def test_offset_geometry():
    assert expected_lines([],38)==0
    assert expected_lines([0,1,2,3],38)==2
    assert expected_lines([24574,24575,24576,24577],38)==3
    assert expected_lines([0,58138],38)==3
    assert expected_lines([0,58138],37)==45852
    assert expected_lines([61439],38)==2
    assert expected_lines([61439],37)==49152


def test_offset_uses_same_commands_and_inherits_rate_updates(tmp_path):
    before,after = images.W7_DDR_RESIDENT,images.W7_DDR_OFFSET
    assert images.identify(0x55CC0101,38)==after
    assert images.identify(0x55CB0101,37)==before
    assert after in images.RESIDENT_IMAGES
    for steps in (1,4,32):
        def make(variant):
            return w7_envelope.compile_model(*case("Jia",None)[:3],variant=variant,
                                              cache=tmp_path,steps=steps,history=False)
        a,b = make(before),make(after)
        assert a.program.cache_key!=b.program.cache_key
        assert a.program.payload==b.program.payload
        for changes in ({2:155.,3:4.},{0:0.},{1:2.}):
            a,b = a.with_rates(changes),b.with_rates(changes)
            assert a.program.rate_request==b.program.rate_request
            assert a.program.payload==b.program.payload
            assert (w7_groups.command(a.schedule,[17,21],16,7)==
                    w7_groups.command(b.schedule,[17,21],16,7))


def test_offset_board_record():
    boot = json.loads((RESULTS/"w7_offset_bringup.json").read_text())
    assert boot["transport"]=="10G UDP" and boot["server"]==38
    assert int(boot["image_id"],16)==images.RELEASES[images.W7_DDR_OFFSET]
    assert boot["first_fault"] is None
    assert all(row["checked"]==65536 for row in boot["capacity_checks"]["runs"])
    data = json.loads((RESULTS/"w7_offset_board.json").read_text())
    records,sweeps = data["records"],data["sweeps"]
    assert data["path"]=="10G" and audit(records,sweeps,data["controls"])==data["summary"]
    late = data["summary"]["sweep"]["late"]
    assert late["37"]["written_lines"]==45852
    assert late["38"]["written_lines"]==2
    warm = next(r for r in sweeps["38"] if r["warm_tables"])
    warm["written_lines"]+=1
    with pytest.raises(ValueError,match="incorrect sweep lines"):
        audit(records,sweeps,data["controls"])
