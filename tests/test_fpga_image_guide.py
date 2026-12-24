"""Keep the operator's release directory in sync, without a local board or store."""
import argparse
from pathlib import Path
import re
from types import SimpleNamespace

from ssafpga import ddr, images, w7
from stage3.run_w7_ddr import release_flags

ROOT = Path(__file__).resolve().parents[1]
GUIDE = ROOT / "docs/fpga_images.md"


def test_image_directory():
    guide = GUIDE.read_text(encoding="utf-8")
    rows = [line for line in guide.splitlines() if line.startswith("| `img_")]
    assert len(rows) == len(images.RELEASES)
    assert f"{len(rows)} bundles and {len(set(images.RELEASES.values()))}" in guide
    seen = set()
    parser = argparse.ArgumentParser()
    release_flags(parser, images.W7_DDR)
    tcl = (ROOT / "stage3/synth/build_image.tcl").read_text(encoding="utf-8")
    ps = (ROOT / "stage3/arm/build_ssab.ps1").read_text(encoding="utf-8")
    pl_ids = dict(re.findall(r"design_b == (\d+)\} \{ set image_id \"32'h([0-9A-F]+)", tcl))
    for line in rows:
        name, ident, server, *details = [s.strip().strip("`") for s in line.split("|")[1:-1]]
        assert name not in seen
        seen.add(name)
        version = int(re.search(r"v(\d+)", server)[1])
        assert ident == f"{images.RELEASES[name]:08X}"
        assert images.identify(int(ident, 16), version) == name
        if name in w7.DDR_IMAGES:
            design, arm, run, change = details
            assert change and arm.startswith("-")
            assert f"[switch]${arm[1:]}" in ps
            assert pl_ids[design] == ident
            assert parser.parse_args([] if run == "—" else [run]).variant == name
    assert seen == images.RELEASES.keys()
    for target in re.findall(r"\]\(([^)#]+)", guide):
        assert (GUIDE.parent / target).is_file(), target


def test_image_capacity_table():
    table = GUIDE.read_text(encoding="utf-8")
    covered = set()
    for line in table.splitlines():
        if not line.startswith("| v"):
            continue
        span, reactions, species, pins, mhz = line.strip("| ").replace(",", "").split(" | ")
        ends = [int(v[1:]) for v in span.split("–")]
        for variant in w7.DDR_IMAGES:
            if ends[0] <= images.W7_SERVERS[variant] <= ends[-1]:
                assert variant not in covered
                covered.add(variant)
                assert int(reactions) == w7.ddr_limit(variant)
                assert int(species) == w7.species_limit(variant)
                assert int(pins) == ddr.Program.pin_limit.fget(SimpleNamespace(variant=variant))
                assert float(mhz.split()[0]) == round(w7.pl_hz(variant) / 1e6, 2)
    assert covered == set(w7.DDR_IMAGES)
