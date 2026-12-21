"""W7 job protocol over the ZC706 10G mailbox. No per-job board resets."""
from __future__ import annotations

from . import config, images, net
from ssa_model.xoroshiro import stream_states

IMAGE_ID = images.RELEASES[images.W7]
SLOTS = 64
HEADER = 20
PL_HZ = 200e6


def image():
    path = images.installed(config.ROOT / "stage3/build" / images.W7)
    if (any(not (path / f).is_file() for f in images.FILES)
            or int((path / "image_id.txt").read_text(), 16) != IMAGE_ID
            or int((path / "ssajob.version").read_text()) != images.W7_VERSION):
        raise ValueError("missing or incompatible W7 10G bundle")
    return path


def serving(link):
    info = link.info()
    return (info["image_id"] == IMAGE_ID and info["lanes"] == 1 and info["M"] == 4096
            and info["N"] == 512 and net.serving(link)
            and link.words(net.A_VERSION, 1) == [images.W7_VERSION])


def idle(link):
    # The state pair holds the completed sequence first, status second.
    done, status = link.words(net.A_STATE, 2)
    return status != net.ST_RUNNING and done == link.words(net.A_CMD, 2)[1]


def activate(link):
    """Use the resident server, or switch once from an idle, restorable SSA release."""
    from .engines import Board, foreign_board_tools
    if serving(link):
        if not idle(link):
            raise net.NetError("W7 board is busy")
        return False
    target = image()
    old = link.info()["image_id"]
    name = next((n for n, ident in images.RELEASES.items() if ident == old), None)
    if not name or old == IMAGE_ID:
        raise net.NetError("expected an active SSA release or a matching W7 server")
    previous = images.store() / name
    images.verify(previous)
    if (foreign_board_tools() or not net.serving(link)
            or link.words(net.A_VERSION, 1) != [int((previous / "ssajob.version").read_text())]
            or not idle(link)):
        raise net.NetError("cannot switch from a busy or mismatched board")
    Board.loaded = None
    try:
        net.bring_up(target, link)
        if not serving(link) or not idle(link):
            raise net.NetError("W7 10G server did not start")
    except Exception:
        net.bring_up(previous, link)
        raise
    return True


def encode(lane, seed, first=0, *, fpga=True, repair=None):
    if not (0 <= seed < 2**64 and 0 <= first <= 2**64-SLOTS):
        raise ValueError("W7 needs an unsigned 64-bit seed and 64 consecutive stream indices")

    def words(v):
        return v & 0xffffffff, v >> 32

    if repair is None:
        repair = fpga
    if repair and not fpga:
        raise ValueError("FPGA tree repair requires FPGA population reduction")
    rng = [w for state in stream_states(seed, first + SLOTS, first) for v in state for w in words(v)]
    return [len(lane.initial), len(lane.channels), lane.ft+lane.frac, *words(lane.end),
            2 if repair else int(fpga), *rng, *lane.initial, *lane.descriptor_words()]


def run(link, lane, seed, first=0, *, fpga=True, repair=None):
    """Submit one group. Return the per-job counters and slot-major final populations."""
    if not serving(link) or not idle(link):
        raise net.NetError("W7 needs an idle 10G W7 server v7")
    words = encode(lane, seed, first, fpga=fpga, repair=repair)
    result = net.run_job(link, words, cb=24, batches=1, timeout=30, poll=.001)
    if result.status != net.ST_DONE:
        raise net.NetError(f"W7 job failed with error {result.err[0]} at {result.err[1]}")
    out = result.out
    if len(out) != HEADER + SLOTS*len(lane.initial) or result.records != SLOTS or out[2] != result.events:
        raise net.NetError("W7 result size or event count mismatch")
    cycles, proposals, events, pauses, scans, updates, writes, edges = out[:8]
    load, run_s, drain, scan, repair_s, flush = [
        (out[i] | out[i+1] << 32)/net.GT_HZ for i in range(8, HEADER, 2)]
    active = cycles / PL_HZ
    if not active or not run_s or run_s != result.drain_s:
        raise net.NetError("invalid W7 timing counters")
    if words[5] == 2 and (writes or flush):
        raise net.NetError("unexpected ARM tree writes in FPGA repair mode")
    metrics = dict(reduction="fpga" if fpga else "arm", repair="fpga" if words[5] == 2 else "arm",
                   repair_s=repair_s, flush_s=flush, service_s=run_s-active,
                   cycles=cycles, candidates=proposals,
                   events=events, barriers=pauses, species_scans=scans, recomputed=updates,
                   mass_and_node_writes=writes, edges=edges, load_s=load, run_s=run_s,
                   drain_s=drain, pl_s=active, scan_s=scan, job_s=result.job_s,
                   wall_s=result.wall_s, udp=result.udp,
                   mean_scan_us=scan*1e6/scans if scans else None,
                   mean_pause_us=(run_s-active)*1e6/pauses if pauses else None,
                   pl_candidates_s=proposals/active, pl_events_s=events/active,
                   run_events_s=events/run_s, loaded_events_s=events/(load+run_s+drain),
                   job_events_s=events/result.job_s, wall_events_s=events/result.wall_s)
    return metrics, out[HEADER:]
