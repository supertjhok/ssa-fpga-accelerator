"""Fresh-stream batches on verified resident 10G images for v19."""
from __future__ import annotations

from copy import deepcopy
from functools import lru_cache
from time import perf_counter
import sys

import numpy as np

from . import config, engines as E, images, net, w7
from .moments import Moments
from ssa_model.lane_a import CompiledModel, LaneConfig
from ssa_model.xoroshiro import matrix_pow2, stream_state


@lru_cache(maxsize=10)
def _byte_jumps(level):
    """Tabulate the existing xoroshiro stream jump for each byte position."""
    columns = matrix_pow2(64 + level)
    lut = np.zeros((16, 256, 2), dtype="<u8")
    for bit in range(8):
        words = [(v & (2**64-1), v >> 64) for v in columns[bit::8]]
        size = 1 << bit
        lut[:, size:2*size] = lut[:, :size] ^ np.asarray(words, dtype="<u8")[:, None]
    return lut


def stream_words(seed, first, count):
    """Double the initialized range at each step, preserving the exact jump sequence."""
    states = np.empty((count, 2), dtype="<u8")
    states[0] = stream_state(seed, first)
    for level in range((count-1).bit_length()):
        start = 1 << level
        length = min(start, count-start)
        indices = states[:length].view("u1")
        values = _byte_jumps(level)[np.arange(16), indices]
        states[start:start+length] = np.bitwise_xor.reduce(values, axis=1)
    return states.view("<u4").ravel()


def verify_idle(link, name):
    folder = images.installed(config.ROOT / "stage3/build" / name)
    if folder.parent != images.store():
        raise ValueError("v19 switching requires a saved, verified release")
    live = link.info()
    if ((live["lanes"], live["M"], live["N"]) != geometry(name)
            or live["image_id"] != images.RELEASES[name] or not net.serving(link)
            or link.words(net.A_VERSION, 1) != [int((folder / "ssajob.version").read_text())]
            or not w7.idle(link)):
        raise net.NetError("expected an idle board with matching image and firmware")
    return live


def switch(link, old, target):
    """Only invoked on dispatch. Bootstrap verified bundles and roll back failed loads."""
    from .engines import Board, await_own_tools, foreign_board_tools
    verify_idle(link, old)
    if old == target:
        return 0.
    await_own_tools()
    if foreign_board_tools():
        raise net.NetError("board programming tools in use")
    for name in (old, target):
        images.verify(images.store() / name)
    verify_idle(link, old)
    start = perf_counter()
    Board.loaded = None
    try:
        net.bring_up(images.store() / target, link)
        verify_idle(link, target)
    except Exception:
        net.bring_up(images.store() / old, link)
        verify_idle(link, old)
        raise
    return perf_counter() - start


def direct_model(p):
    if (not p.lane_size or p.max_order > 2 or any(not 0 <= x < 2**17 or int(x) != x for x in p.network.x0)
            or any(r.c <= 0 or any(not -128 <= v <= 127 for v in r.net().values())
                   for r in p.network.reactions)):
        raise ValueError("model exceeds direct lane limits")
    cfg = LaneConfig(count_bits=17)
    m = CompiledModel.from_network(p.network, cfg.Mc)
    if any(not -512 <= e <= 511 for e in m.ce):
        raise ValueError("rate exceeds direct lane exponent range")
    return m


def direct_job(link, model, live, T, seed, first, active, timeout, cache=None):
    """Enable the DMA record path with zero restarts. Every slot emits exactly once."""
    path = str(config.ROOT / "stage2")
    if path not in sys.path:
        sys.path.insert(0, path)
    import host

    width = live["lanes"]
    if not 1 <= active <= width:
        raise ValueError("invalid direct lane count")
    g = host.Geometry(live["M"], live["N"])
    used = (1 << active) - 1
    if cache is None:
        cache = {}
    if active not in cache:
        cache[active] = _template(host, g, model, T, active, used)
    template, positions = cache[active]
    words = template.copy()
    words[positions] = stream_words(seed, first, active*g.K)
    result = net.run_job(link, words.tolist(), nsp=len(model.x0), cb=g.CB, batches=E.BATCHES,
                         timeout=timeout or 300., poll=.001)
    report = [v for lane in range(active) for v in (0x43, lane, *([1]*g.K))]
    if (result.status != net.ST_DONE or result.records != active*g.K or result.flagged
            or result.mom is None or result.drain_s <= 0 or result.out != report + [0x52, host.A_ERR, 0]):
        raise net.NetError(f"invalid direct batch: {result.err}, {result.records} records, {result.flagged} flags")
    if (not np.isfinite(result.mom).all() or not np.all(result.mom[:, :, 0] == result.records//E.BATCHES)):
        raise net.NetError("invalid direct lane moments")
    parts = [Moments(float(b[0, 0]), *(v.copy() for v in b.T[1:])) for b in result.mom]
    return result, parts


def _template(host, g, model, T, active, used):
    """Cache one immutable bus program per width. Patch only the RNG write operands."""
    prog = host.Program()
    prog.w(host.A_RUN, 0)
    prog.poll(host.A_IDLE, used, used)
    host.load_model(prog, g, model, LaneConfig(count_bits=g.CB), T, used)
    for i in range(active):
        host.load_slots(prog, g, model.x0, i, 1, 0)
        host.set_refill(prog, g, model.x0, i, 0)
    host.dma_setup(prog, 0x10000000, 20)
    prog.w(host.A_RUN, used)
    prog.dma_drain(used, g.rec_words, 2)
    prog.w(host.A_RUN, 0)
    prog.poll(host.A_IDLE, used, used)
    prog.w(host.A_DMA_CTL, 0)
    prog.r(host.A_ERR)
    words, positions = [], []
    for op in prog.ops:
        encoded = net.encode([op])
        if op.startswith("W ") and host.A_STG_RNG <= encoded[1] < host.A_STG_RNG+4:
            positions.append(len(words)+2)
        words.extend(encoded)
    if len(positions) != 4*g.K*active:
        raise ValueError("unexpected RNG layout")
    return np.array(words, dtype="<u4"), np.array(positions)


ARRAYS = {images.W7_ARRAY: (4, False, None), images.W7_FIVE: (5, True, None),
          images.W7_SHARED: (5, False, None), images.W7_AUTO: (5, False, images.W7_AUTO)}
DIRECT = {name: tuple(map(int, name.split("_")[1].split("x")))
          for name, code in images.RELEASES.items() if code >> 16 in (0x55A1, 0x55A3)
          and not name.startswith("img_vx")}


def geometry(name):
    if name in DIRECT:
        return DIRECT[name]
    if name in ARRAYS:
        return ARRAYS[name][0], 4096, 512
    return 1, w7.ddr_limit(name), w7.species_limit(name)


def family(name):
    return "direct" if name in DIRECT else "array" if name in ARRAYS else "ddr"


def options(p, counts, loaded, policy, reuse, events, *, scheduled=None):
    """Select the DDR release, then price compatible families before sampling."""
    aligned = all(n % 64 == 0 for n in counts)
    direct = None
    if aligned:
        try:
            direct = direct_model(p)
        except (ValueError, OverflowError):
            pass
    rows = []
    # Keep the existing direct-lane cost comparison for small auto jobs.
    # DDR execution estimates alone cannot distinguish rejection envelopes.
    select_ddr = policy == "ddr" or (policy == "auto" and p.lane_size is None)
    profile = p.ddr_profile if policy in ('auto', 'ddr', 'loaded') else None
    candidates = (w7.ddr_candidates(p.network.x0, images.AUTO_DDR_IMAGES, profile=profile)
                  if select_ddr else images.AUTO_DDR_IMAGES)
    for name in dict.fromkeys((loaded, *DIRECT, *ARRAYS, *candidates)):
        kind = family(name)
        if policy not in ("auto", "loaded", kind) or (policy == "loaded" and name != loaded):
            continue
        width, m, n = geometry(name)
        if p.M > m or p.N > n or (kind != "ddr" and not aligned):
            continue
        if kind == "direct" and direct is None:
            continue
        if kind == "ddr" and name not in images.AUTO_DDR_IMAGES:
            continue
        if name != loaded:
            try:
                if images.installed(config.ROOT/"stage3/build"/name).parent != images.store():
                    continue
            except (ValueError, OSError):
                continue
        # Fallback sizes must fit but are mutually exclusive with one another.
        calls = costs(name, scheduled if scheduled is not None else counts, events)
        setup = 0. if name == loaded else E.Board.net_program_s
        row = dict(image=name, family=kind, lanes=width, load_s=setup,
                   predicted_s=setup/reuse+sum(calls), calls_s=calls)
        if kind == "ddr":
            row["bounds"] = w7.ddr_bounds(p.network.x0, name, profile=profile)
            row["copy_profile"] = deepcopy(profile)
        rows.append(row)
    if select_ddr:
        # Filter only after capacity and archive verification. A loaded
        # older image remains a fallback when neither new release is usable.
        available = {r["image"] for r in rows}
        target = next((v for v in candidates if v in images.EXTENDED_IMAGES and v in available), None)
        if target:
            rows = [r for r in rows if r["family"] != "ddr" or r["image"] == target]
    return sorted(rows, key=lambda q: q["predicted_s"]), direct


def costs(name, counts, events):
    width = geometry(name)[0]
    if name in DIRECT:
        return [((n+64*width-1)//(64*width)) * (.004 + events*64/200e6) + .000008*n for n in counts]
    if name in ARRAYS:
        rate = 130e6 if name == images.W7_AUTO else 95e6
        return [((n+64*width-1)//(64*width)) * (.005 + events*64/rate) + .003*n/64 for n in counts]
    return [((n+15)//16)*.0058 + events*n/55e6 for n in counts]
