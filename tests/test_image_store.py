"""Cold start from archived board images, including machines without a build tree."""
import pytest

from ssafpga import config, images, engines as E, Model
from ssafpga.lane_w5 import I


def make_release(name, tmp_path):
    build = config.ROOT / "stage3/build" / name
    build.mkdir(parents=True)
    for filename in images.FILES[:2]:
        (build / filename).write_bytes(b"test bitstream or Tcl")
    ident = f"{images.RELEASES[name]:08X}"
    if name.endswith("_w5b_net") or "refined" in name:
        (build / "image_id.txt").write_text(ident)
    else:
        (build / "vivado.log").write_text(f"RESULT lanes=4 image_id=32'h{ident} wns=0.1")
    elf = tmp_path / "server.elf"
    elf.write_bytes(b"test server")
    version = 4 if "_vx" in name else 5
    images.archive(name, elf, version)
    images.archive(name, elf, version)
    elf.write_bytes(b"changed")
    with pytest.raises(FileExistsError):
        images.archive(name, elf, version)
    build.rename(build.with_name("offline_" + name))
    return images.store() / name


@pytest.fixture
def release_root(monkeypatch, tmp_path):
    monkeypatch.setattr(config, "ROOT", tmp_path / "repo")
    monkeypatch.setenv("SSA_IMAGE_STORE", str(tmp_path / "archive"))
    monkeypatch.setenv("SSA_ARM_WORK", str(tmp_path / "no_arm_workspace"))
    monkeypatch.setattr(E, "foreign_board_tools", lambda: [])
    return tmp_path


def test_direct_cold_start_and_damage(release_root):
    legacy = make_release("img_9x16x16_net", release_root)
    newer = make_release("img_8x16x16_w5b_net", release_root)
    m = I.ModelIR("test", ["X"], [0], [I.Reaction("r", {0:1}, I.MassAction(1., {}))],
                  observables=[I.Observable("square", [["n",0], ["n",0], ["*"]])])
    p = E.Problem(Model(None, release_root / "m.xml", m), 1., times=(0., 1.))
    b = E.Board()
    assert b.net_image(p) == legacy and b.eligible(p) is None
    m.reactions[0].prop = I.Program("time", [["t"]])
    assert b.net_image(p) == newer and b.eligible(p) is None
    assert b.lanes(p) == 8 and b.image_id(p) == 0x55A30810
    assert images.server(newer).read_bytes() == b"test server"
    (newer / "ssa_zc706.bit").write_bytes(b"corrupt")
    assert b.net_image(p) is None
    with pytest.raises(ValueError, match="integrity"):
        images.verify(newer)


def test_voxel_cold_start(release_root, monkeypatch):
    board = E.BoardVx()
    for attr, name in (("image","img_vx4x16x16_net"), ("refined_image","img_vx4x16x16_refined_net")):
        make_release(name, release_root)
        monkeypatch.setattr(board, attr, config.ROOT / "stage3/build" / name)
    assert board.local_image().name == board.image.name
    board.configure(.05, 3)
    assert board.local_image().name == board.refined_image.name
    assert images.server(board.local_image()).is_file()
    (board.local_image() / "ssajob.elf").write_bytes(b"bad")
    assert board.local_image() is None
