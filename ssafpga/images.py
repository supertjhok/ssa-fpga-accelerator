"""Archive and verify deployable 10G images independently of Vivado builds.

python -m ssafpga.images [--save --direct-server PATH --voxel-server PATH]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import tempfile

from . import config

# Only released configurations. Never discover arbitrary scratch builds.
W7_SCAN = "img_w7_1x4096_net"
W7 = "img_w7_1x4096_repair_net"
W7_VERSION = 7
W7_ARRAY = "img_w7_4x4096_net"
W7_FIVE = "img_w7_5x4096_net"
W7_SHARED = "img_w7_5x4096_shared_net"
W7_AUTO = "img_w7_5x4096_auto_net"
W7_DDR = "img_w7_ddr_net"
W7_DDR_PL = "img_w7_ddr_pl_net"
W7_DDR_AUTO = "img_w7_ddr_auto_net"
W7_DDR_HP = "img_w7_ddr_hp_net"
W7_DDR_MIG = "img_w7_ddr_mig_net"
W7_DDR_PIPE = "img_w7_ddr_pipe_net"
W7_DDR_FLOW = "img_w7_ddr_flow_net"
W7_DDR_WIDE = "img_w7_ddr_wide_net"
W7_DDR_PREFETCH = "img_w7_ddr_prefetch_net"
W7_DDR_PAIR = "img_w7_ddr_pair_net"
W7_DDR_QUAD = "img_w7_ddr_quad_net"
W7_DDR_BURST = "img_w7_ddr_burst_net"
W7_DDR_II2 = "img_w7_ddr_ii2_net"
W7_DDR_WINDOW = "img_w7_ddr_window_net"
W7_DDR_COMPACT = "img_w7_ddr_compact_net"
W7_DDR_INCREMENTAL = "img_w7_ddr_incremental_net"
W7_DDR_RAPID = "img_w7_ddr_rapid_net"
W7_DDR_RESTORE = "img_w7_ddr_restore_net"
W7_DDR_OFFSET = "img_w7_ddr_offset_net"
W7_DDR_RESIDENT = "img_w7_ddr_resident_net"
W7_DDR_COMPILED = "img_w7_ddr_compiled_net"
W7_DDR_GROUPS = "img_w7_ddr_groups_net"
W7_DDR_ENVELOPE = "img_w7_ddr_envelope_net"
W7_DDR_THIN = "img_w7_ddr_thin_net"
W7_DDR_VOLUME = "img_w7_ddr_volume_net"
W7_DDR_PARALLEL = "img_w7_ddr_parallel_net"
W7_DDR_OVERLAP = "img_w7_ddr_overlap_net"
W7_DDR_SPARSE = "img_w7_ddr_sparse_net"
W7_DDR_EXT = "img_w7_ddr_ext_net"
W7_DDR_GUARD = "img_w7_ddr_guard_net"
# Keep v24 ahead of v25 in the legacy fallback order (docs/w7_ddr_compact.md).
# Prefer the 200 MHz v27 release for dense workloads. The supervisor
# promotes v28 explicitly for low-copy models.
RESTORE_IMAGES = (W7_DDR_RESTORE, W7_DDR_RAPID)
RESIDENT_IMAGES = (W7_DDR_RESIDENT, W7_DDR_OFFSET, *RESTORE_IMAGES)
COMPILED_IMAGES = (W7_DDR_COMPILED, *RESIDENT_IMAGES)
GROUP_IMAGES = (W7_DDR_GROUPS, *COMPILED_IMAGES)
ENVELOPE_IMAGES = (W7_DDR_ENVELOPE, *GROUP_IMAGES)
VOLUME_IMAGES = (W7_DDR_VOLUME, W7_DDR_INCREMENTAL, W7_DDR_THIN, *ENVELOPE_IMAGES)
PARALLEL_IMAGES = (W7_DDR_PARALLEL, *VOLUME_IMAGES)
PROFILE_IMAGES = (W7_DDR_OVERLAP, *PARALLEL_IMAGES)
SPARSE_IMAGES = (W7_DDR_SPARSE, *PROFILE_IMAGES)
EXTENDED_IMAGES = (W7_DDR_EXT, *SPARSE_IMAGES)
II2_IMAGES = (W7_DDR_WINDOW, *EXTENDED_IMAGES, W7_DDR_GUARD, W7_DDR_COMPACT, W7_DDR_II2)
BURST_IMAGES = (*II2_IMAGES, W7_DDR_BURST)
PREFETCH_IMAGES = (*BURST_IMAGES, W7_DDR_QUAD, W7_DDR_PAIR, W7_DDR_PREFETCH)
WIDE_IMAGES = (*PREFETCH_IMAGES, W7_DDR_WIDE)
FLOW_IMAGES = (*WIDE_IMAGES, W7_DDR_FLOW)
PIPE_IMAGES = (*FLOW_IMAGES, W7_DDR_PIPE)
MIG_IMAGES = (*PIPE_IMAGES, W7_DDR_MIG)
DIRECT_DDR_IMAGES = (*MIG_IMAGES, W7_DDR_HP)
AUTO_DDR_IMAGES = (*DIRECT_DDR_IMAGES, W7_DDR_AUTO)
W7_SERVERS = {W7_SCAN: 6, W7: W7_VERSION, W7_ARRAY: 8, W7_FIVE: 9, W7_SHARED: 9,
              W7_AUTO: 10, W7_DDR: 11, W7_DDR_PL: 12, W7_DDR_AUTO: 13, W7_DDR_HP: 14, W7_DDR_MIG: 15, W7_DDR_PIPE: 16, W7_DDR_FLOW: 17, W7_DDR_WIDE: 18, W7_DDR_PREFETCH: 19, W7_DDR_PAIR: 20, W7_DDR_QUAD: 21, W7_DDR_BURST: 22, W7_DDR_II2: 23, W7_DDR_WINDOW: 24, W7_DDR_COMPACT: 25, W7_DDR_GUARD: 26, W7_DDR_EXT: 27, W7_DDR_SPARSE: 28, W7_DDR_OVERLAP: 29, W7_DDR_PARALLEL: 30, W7_DDR_VOLUME: 31, W7_DDR_INCREMENTAL: 32, W7_DDR_THIN: 33, W7_DDR_ENVELOPE: 34, W7_DDR_GROUPS: 35, W7_DDR_COMPILED: 36, W7_DDR_RESIDENT: 37, W7_DDR_OFFSET: 38, W7_DDR_RESTORE: 39, W7_DDR_RAPID: 40}
RELEASES = {
    W7_SCAN: 0x55B20100, W7: 0x55B30101, W7_ARRAY: 0x55B40401,
    W7_FIVE: 0x55B50501, W7_SHARED: 0x55B50502,
    W7_AUTO: 0x55B60501, W7_DDR: 0x55B70101, W7_DDR_PL: 0x55B80101, W7_DDR_AUTO: 0x55B90101,
    W7_DDR_HP: 0x55BA0101, W7_DDR_MIG: 0x55BB0101, W7_DDR_PIPE: 0x55BC0101, W7_DDR_FLOW: 0x55BD0101,
    W7_DDR_WIDE: 0x55BE0101, W7_DDR_PREFETCH: 0x55BF0101, W7_DDR_PAIR: 0x55C00101, W7_DDR_QUAD: 0x55C10101, W7_DDR_BURST: 0x55C20101, W7_DDR_II2: 0x55C30101, W7_DDR_WINDOW: 0x55C40101, W7_DDR_COMPACT: 0x55C50101, W7_DDR_GUARD: 0x55C60101, W7_DDR_EXT: 0x55C70101, W7_DDR_SPARSE: 0x55C80101, W7_DDR_OVERLAP: 0x55C90101, W7_DDR_PARALLEL: 0x55CA0101, W7_DDR_VOLUME: 0x55CA0101,
    W7_DDR_INCREMENTAL: 0x55CA0101, W7_DDR_THIN: 0x55CB0101, W7_DDR_ENVELOPE: 0x55CB0101, W7_DDR_GROUPS: 0x55CB0101, W7_DDR_COMPILED: 0x55CB0101, W7_DDR_RESIDENT: 0x55CB0101, W7_DDR_OFFSET: 0x55CC0101, W7_DDR_RESTORE: 0x55CD0101, W7_DDR_RAPID: 0x55CE0101,
    "img_9x16x16_net": 0x55A10910, "img_7x24x16_net": 0x55A10718, "img_5x32x16_net": 0x55A10520,
    "img_8x16x16_w5b_net": 0x55A30810, "img_6x24x16_w5b_net": 0x55A30618, "img_5x32x16_w5b_net": 0x55A30520,
    # Rate tables for nonlinear laws (docs/rational_lane.md). The supervisor picks it for models that need them.
    "img_8x16x16_rt6_net": 0x55A40810, "img_7x16x16_ws6_net": 0x55A50710,
    "img_vx4x16x16_net": 0x55A10410, "img_vx4x16x16_refined_net": 0x55A20410,
}
FILES = ("ssa_zc706.bit", "ssa_zc706_ps7_init.tcl", "image_id.txt", "ssajob.elf", "ssajob.version")


def identify(image_id, version):
    """v30–32 and v33–37 each share a bitstream. The server distinguishes their protocols."""
    return next((k for k, v in RELEASES.items() if v == image_id
                 and (k not in W7_SERVERS or version == W7_SERVERS[k])), None)


def live_variant(link, image_id):
    """Only shared bitstreams need a protocol read for identification."""
    from . import net
    names = [k for k,v in RELEASES.items() if v == image_id]
    if len(names) > 1:
        return identify(image_id, link.words(net.A_VERSION, 1)[0])
    return names[0] if names else None


def store():
    return Path(os.environ.get("SSA_IMAGE_STORE", config.ROOT.with_name(config.ROOT.name + "_images")))


def server(image):
    if image is not None and (image.parent == store() or image.name in W7_SERVERS):
        return image / "ssajob.elf"
    return config.arm_work() / "ws" / "ssajob" / "build" / "ssajob.elf"


def _manifest(folder, name):
    return dict(name=name, image_id=f"{RELEASES[name]:08X}",
                sha256={f: hashlib.sha256((folder / f).read_bytes()).hexdigest() for f in FILES})


def verify(folder):
    name = folder.name
    if name not in RELEASES or json.loads((folder / "manifest.json").read_text()) != _manifest(folder, name):
        raise ValueError(f"image file integrity check failed: {folder}")
    if int((folder / "image_id.txt").read_text(), 16) != RELEASES[name]:
        raise ValueError(f"wrong image ID: {folder}")
    version = int((folder / "ssajob.version").read_text())
    if name in W7_SERVERS and version != W7_SERVERS[name]:
        raise ValueError(f"incorrect W7 server version: {folder}")
    if name not in W7_SERVERS and version < (4 if name.startswith("img_vx") else 5):
        raise ValueError(f"incorrect job server version: {folder}")


def installed(build):
    """Prefer saved releases. Never substitute a build for a damaged archive."""
    folder = store() / build.name
    if build.parent != config.ROOT / "stage3/build" or build.name not in RELEASES or not folder.exists():
        return build
    # Check hashes once per process, and again if any file changes.
    signature = [(s.st_size, s.st_mtime_ns) for s in
                 ((folder / f).stat() for f in (*FILES, "manifest.json"))]
    if _checked.get(folder) != signature:
        verify(folder)
        _checked[folder] = signature
    return folder


_checked = {}


def archive(name, elf, version):
    """Publish a complete bundle atomically. Never overwrite a release."""
    source = config.ROOT / "stage3/build" / name
    target = store() / name
    expected = f"{RELEASES[name]:08X}"
    marker = source / "image_id.txt"
    if marker.is_file():
        identity = marker.read_text().strip()
    else:
        match = re.search(r"^RESULT .*image_id=32'h([0-9A-F]{8}) ", (source / "vivado.log").read_text(), re.M)
        identity = match[1] if match else None
    if identity != expected:
        raise ValueError(f"{source}: expected image {expected}, found {identity}")
    store().mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=store()) as tmp:
        folder = Path(tmp) / name
        folder.mkdir()
        for f in FILES[:2]:
            shutil.copy2(source / f, folder / f)
        shutil.copy2(elf, folder / "ssajob.elf")
        (folder / "image_id.txt").write_text(expected + "\n")
        (folder / "ssajob.version").write_text(f"{version}\n")
        manifest = _manifest(folder, name)
        (folder / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        verify(folder)
        if target.exists():
            verify(target)
            if manifest != _manifest(target, name):
                raise FileExistsError(f"{target} differs. Use another SSA_IMAGE_STORE for a new release.")
        else:
            folder.rename(target)


def inventory():
    rows = []
    for name, identity in RELEASES.items():
        folder = store() / name
        row = dict(name=name, image_id=f"{identity:08X}", path=str(folder), status="missing")
        if folder.exists():
            try:
                verify(folder)
                row.update(status="verified", server=int((folder / "ssajob.version").read_text()))
            except (OSError, ValueError) as exc:
                row.update(status="invalid", error=str(exc))
        rows.append(row)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save", action="store_true")
    parser.add_argument("--w7-server", type=Path, help="tested W7 v7 server (otherwise keep the saved W7 bundle)")
    parser.add_argument("--w7-array-server", type=Path, help="tested four-lane W7 v8 server")
    parser.add_argument("--w7-five-server", type=Path, help="tested private-table W7 v9 server")
    parser.add_argument("--w7-shared-server", type=Path, help="tested shared-table W7 v9 server")
    parser.add_argument("--w7-auto-server", type=Path, help="tested W7 v10 autonomous server")
    parser.add_argument("--w7-ddr-server", type=Path, help="tested W7 v11 DDR server")
    parser.add_argument("--w7-ddr-pl-server", type=Path, help="tested W7 v12 DDR proposal server")
    parser.add_argument("--w7-ddr-parallel-server", type=Path, help="W7 v30 parallel repairs")
    parser.add_argument("--w7-ddr-incremental-server", type=Path, help="W7 v32 incremental repair")
    parser.add_argument("--w7-ddr-rapid-server", type=Path, help="W7 v40 proposal and repair overlap")
    parser.add_argument("--w7-ddr-restore-server", type=Path, help="W7 v39 incremental selector and population restore")
    parser.add_argument("--w7-ddr-offset-server", type=Path, help="W7 v38 addressed PL DDR descriptor writes")
    parser.add_argument("--w7-ddr-resident-server", type=Path, help="W7 v37 PS DDR model pool")
    parser.add_argument("--w7-ddr-compiled-server", type=Path, help="W7 v36 descriptor reuse")
    parser.add_argument("--w7-ddr-groups-server", type=Path, help="W7 v35 ARM group batches")
    parser.add_argument("--w7-ddr-envelope-server", type=Path, help="W7 v34 adaptive envelopes")
    parser.add_argument("--w7-ddr-thin-server", type=Path, help="W7 v33 candidate-time thinning")
    parser.add_argument("--w7-ddr-volume-server", type=Path, help="W7 v31 volume schedules")
    parser.add_argument("--w7-ddr-overlap-server", type=Path, help="W7 v29 overlapped repairs")
    parser.add_argument("--w7-ddr-sparse-server", type=Path, help="W7 v28 selectable sparse bounds")
    parser.add_argument("--w7-ddr-ext-server", type=Path, help="W7 v27 extended address and batch server")
    parser.add_argument("--w7-ddr-guard-server", type=Path, help="W7 v26 guarded repair and short selection server")
    parser.add_argument("--w7-ddr-compact-server", type=Path, help="W7 v25 compact repair and group selector server")
    parser.add_argument("--w7-ddr-window-server", type=Path, help="W7 v24 32-token repair server")
    parser.add_argument("--w7-ddr-ii2-server", type=Path, help="tested W7 v23 two-clock repair server")
    parser.add_argument("--w7-ddr-burst-server", type=Path, help="tested W7 v22 programmable server")
    parser.add_argument("--w7-ddr-quad-server", type=Path, help="tested W7 v21 four-way cold selector server")
    parser.add_argument("--w7-ddr-pair-server", type=Path, help="tested W7 v20 paired cold selector server")
    parser.add_argument("--w7-ddr-prefetch-server", type=Path, help="tested W7 v19 repair prefetch server")
    parser.add_argument("--w7-ddr-wide-server", type=Path, help="tested W7 v18 extended DDR server")
    parser.add_argument("--w7-ddr-flow-server", type=Path, help="tested W7 v17 continuous PL DRAM server")
    parser.add_argument("--w7-ddr-pipe-server", type=Path, help="tested W7 v16 pipelined PL DRAM server")
    parser.add_argument("--w7-ddr-mig-server", type=Path, help="tested W7 v15 PL DRAM server")
    parser.add_argument("--w7-ddr-hp-server", type=Path, help="tested W7 v14 direct DDR server")
    parser.add_argument("--w7-ddr-auto-server", type=Path, help="tested W7 v13 autonomous DDR server")
    parser.add_argument("--direct-server", type=Path, help="board-tested v5 ssajob.elf")
    parser.add_argument("--voxel-server", type=Path, help="board-tested v4 ssajob.elf")
    args = parser.parse_args()
    if args.save and not (args.direct_server and args.voxel_server):
        parser.error("--save requires both tested server executables")
    print(store())
    for name, identity in RELEASES.items():
        if name in W7_SERVERS:
            elf = {W7: args.w7_server, W7_ARRAY: args.w7_array_server,
                   W7_FIVE: args.w7_five_server, W7_SHARED: args.w7_shared_server,
                   W7_AUTO: args.w7_auto_server, W7_DDR: args.w7_ddr_server,
                   W7_DDR_PL: args.w7_ddr_pl_server, W7_DDR_AUTO: args.w7_ddr_auto_server,
                   W7_DDR_HP: args.w7_ddr_hp_server, W7_DDR_MIG: args.w7_ddr_mig_server,
                   W7_DDR_PIPE: args.w7_ddr_pipe_server, W7_DDR_FLOW: args.w7_ddr_flow_server,
                   W7_DDR_WIDE: args.w7_ddr_wide_server,
                   W7_DDR_PREFETCH: args.w7_ddr_prefetch_server,
                   W7_DDR_PAIR: args.w7_ddr_pair_server,
                   W7_DDR_QUAD: args.w7_ddr_quad_server,
                   W7_DDR_BURST: args.w7_ddr_burst_server,
                   W7_DDR_II2: args.w7_ddr_ii2_server,
                   W7_DDR_WINDOW: args.w7_ddr_window_server,
                   W7_DDR_COMPACT: args.w7_ddr_compact_server,
                   W7_DDR_INCREMENTAL: args.w7_ddr_incremental_server,
                   W7_DDR_RAPID: args.w7_ddr_rapid_server,
                   W7_DDR_RESTORE: args.w7_ddr_restore_server,
                   W7_DDR_OFFSET: args.w7_ddr_offset_server,
                   W7_DDR_RESIDENT: args.w7_ddr_resident_server,
                   W7_DDR_COMPILED: args.w7_ddr_compiled_server,
                   W7_DDR_GROUPS: args.w7_ddr_groups_server,
                   W7_DDR_ENVELOPE: args.w7_ddr_envelope_server,
                   W7_DDR_THIN: args.w7_ddr_thin_server,
                   W7_DDR_VOLUME: args.w7_ddr_volume_server,
                   W7_DDR_PARALLEL: args.w7_ddr_parallel_server,
                   W7_DDR_OVERLAP: args.w7_ddr_overlap_server,
                   W7_DDR_SPARSE: args.w7_ddr_sparse_server,
                   W7_DDR_EXT: args.w7_ddr_ext_server, W7_DDR_GUARD: args.w7_ddr_guard_server}.get(name)
            if args.save and elf:
                archive(name, elf, W7_SERVERS[name])
            elif not (store() / name).exists():
                print(f"{identity:08X}  {name}  not installed")
                continue
        elif args.save:
            voxel = name.startswith("img_vx")
            archive(name, args.voxel_server if voxel else args.direct_server, 4 if voxel else 5)
        verify(store() / name)
        print(f"{identity:08X}  {name}  OK")


if __name__ == "__main__":
    main()
