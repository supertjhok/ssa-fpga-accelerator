"""Content-addressed, non-executable DDR program cache and residency feedback."""
from __future__ import annotations

from copy import deepcopy
from functools import lru_cache
import hashlib
import json
import os
from pathlib import Path
import struct
import tempfile
import zlib

from . import config, images
from ssa_model.lane_a import LaneConfig
from ssa_model.lane_b import Channel, LaneB


def directory():
    value = os.environ.get("SSA_MODEL_CACHE")
    return Path(value) if value else config.ROOT / ".ssa_cache/ddr"


def key(network, horizon, capacity):
    # Include the actual network, not its pathname. A caller can edit rates
    # and initial populations after import. Exclude seeds and output names.
    h = hashlib.sha256(b"w7-ddr-format-1")
    for src in ("ssafpga/ddr.py", "ssafpga/ddr_cache.py", "study/w7_partition.py",
                "study/mfk.py", "stage1/ssa_model/lane_a.py", "stage1/ssa_model/lane_b.py"):
        h.update(hashlib.sha256((Path(__file__).resolve().parents[1]/src).read_bytes()).digest())
    h.update(json.dumps([float(horizon), capacity, network.x0,
                         [(r.reactants, r.products, r.c) for r in network.reactions]],
                        separators=(",", ":"), allow_nan=False).encode())
    return h.hexdigest()


def write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    f = tempfile.NamedTemporaryFile(dir=path.parent, delete=False)
    try:
        with f:
            f.write(data)
        os.replace(f.name, path)
    finally:
        Path(f.name).unlink(missing_ok=True)


def save(program, *, path=None, extra=None):
    # Keep just the wire words and the planner output. No object deserialization.
    metadata = json.dumps(dict(key=program.cache_key, plan=program.plan, order=program.order,
                               ft=program.lane.ft, end=program.lane.end, frac=program.lane.frac, extra=extra),
                          separators=(",", ":"), allow_nan=False).encode()
    body = struct.pack("<I", len(metadata)) + metadata + program.payload
    if extra is not None:
        # Freshly compiled immutable records can seed the same two-entry
        # cache used after a disk load. Never share an editable list.
        encoded = program.payload[-36*len(program.order):]
        _channel_slot(encoded)["records"] = tuple(program.lane.channels)
    write(path or directory() / (program.cache_key+".bin"), hashlib.sha256(body).digest()+body)


def lookup(cache_key, variant, *, profile=None):
    """Missing or partially written cache entries simply require recompilation."""
    try:
        return read_program(directory() / (cache_key+".bin"), cache_key, variant, profile)[0]
    except (OSError, ValueError, KeyError, TypeError, AttributeError, struct.error, IndexError):
        return None


def read_program(path, cache_key, variant, profile=None, *, restore_policy=False):
    from .ddr import Program
    from .w7 import ddr_limit, species_limit
    if path.stat().st_size > 8*1024*1024:
        raise ValueError("oversized DDR cache entry")
    raw = path.read_bytes()
    body = memoryview(raw)[32:]
    if hashlib.sha256(body).digest() != raw[:32]:
        raise ValueError("damaged DDR cache entry")
    size, = struct.unpack_from("<I", body)
    meta = json.loads(body[4:4+size].tobytes())
    payload = body[4+size:]
    n,m,b = struct.unpack_from("<III", payload)
    if (meta["key"] != cache_key or not 0 < n <= species_limit(variant) or not 0 < m <= ddr_limit(variant) or not 0 < b <= 128
            or len(payload) != 4*(3+b+3072+n+9*m) or sorted(meta["order"]) != list(range(m))):
        raise ValueError("invalid cached geometry")
    words = list(struct.unpack(f"<{len(payload)//4}I", payload))
    sizes = words[3:3+b]
    if sum(sizes)!=m or min(sizes)<1 or max(sizes)>4096 or len(meta["plan"]["residency"]["weights"])!=b:
        raise ValueError("invalid cached block layout")
    start = 3+b+3072
    initial = words[start:start+n]
    encoded = payload[4*(start+n):].tobytes()
    slot = _channel_slot(encoded)
    if "records" not in slot:
        slot["records"] = _channels(encoded)
    channels = list(slot["records"])
    lane = LaneB(channels, initial, meta["frac"], meta["ft"], meta["end"], deepcopy(_default_config()))
    extra = meta.get("extra")
    if restore_policy:
        if extra["policy"] not in ("legacy","sparse"):
            raise ValueError("invalid cached policy")
        profile = dict(sparse=extra["policy"]=="sparse")
    program = Program(lane, meta["plan"], meta["order"], sizes, words, zlib.crc32(payload), variant,
                      cache_key=cache_key, cache_status="hit", profile=profile)
    program.payload = bytes(payload)
    return program, extra


@lru_cache(maxsize=1)
def _default_config():
    return LaneConfig()


@lru_cache(maxsize=2)
def _channel_slot(encoded):
    return {}


def _channels(encoded):
    # Channel is frozen and its fields are immutable. Share the records,
    # giving each caller its own editable list. Validate the file on every hit.
    words = struct.unpack(f"<{len(encoded)//4}I", encoded)
    channels = []
    # Signed byte shift, unsigned multiplicity offsets and signed count changes.
    for i in range(0, len(words), 9):
        rate = words[i]
        factors = tuple((v & 65535, v>>16) for v in words[i+1:i+5] if v!=0xffffffff)
        changes = tuple((v & 65535, (v>>16)-(65536 if v>>31 else 0))
                        for v in words[i+5:i+9] if v!=0xffffffff)
        channels.append(Channel(rate & 0xffffff, (rate>>24)-(256 if rate>>31 else 0), factors, changes))
    return tuple(channels)


def feedback_path(program, slots):
    suffix = f".v{images.W7_SERVERS[program.variant]}" if program.variant in images.BURST_IMAGES else ""
    if program.variant in images.SPARSE_IMAGES:
        suffix += "."+program.policy
    return directory() / f"{program.cache_key}.{slots}{suffix}.json"


def observed(program, slots):
    if program.cache_key:
        try:
            data = json.loads(feedback_path(program, slots).read_bytes())
            counts, pins = data["counts"], data["pins"]
            if (data["ticket"] == program.ticket and data["slots"] == slots
                    and isinstance(counts, list) and len(counts)==len(program.sizes)
                    and all(type(x) is int and 0<=x<2**32 for x in counts)
                    and type(data["cold_refreshes"]) is int and data["cold_refreshes"]>=0
                    and isinstance(pins, list) and 0<len(pins)<=program.pin_limit
                    and all(type(b) is int and 0<=b<len(counts) for b in pins)
                    and len(set(pins))==len(pins)):
                return data
        except (OSError, ValueError, KeyError, TypeError):
            pass
    return None


def learn(program, slots, counts, pins=None, cold_refreshes=0, *, row=None):
    if program.cache_key:
        try:
            profile = {}
            if program.variant in images.BURST_IMAGES and row:
                cycles = row["scheduler_cycles"]
                profile = dict(cold_cycles=cycles["cold"], service_cycles=cycles["service"],
                               restored=row["restored"], load_us=round(row["load_s"]*1e6),
                               reused=bool(row["reused_list"]))
            write(feedback_path(program, slots),
                  json.dumps(dict(ticket=program.ticket, slots=slots, counts=counts,
                                  pins=pins or [], cold_refreshes=cold_refreshes, **profile)).encode())
        except OSError:
            pass  # A read-only cache must never invalidate a completed ensemble.


def _burst_residency(program, previous, predicted, source):
    # v21 ZC706, microseconds. Dense misses overlap, isolated misses
    # interrupt issue. A hot bank costs ~1.6 ms for a full 4096-leaf fill.
    total = sum(predicted)
    current = previous["pins"] if previous else []
    misses = total-sum(predicted[i] for i in current)
    price = .11 if misses > .5*total else .23 if misses > .1*total else .42
    change = 0.
    if previous:
        def counter(key):
            x = previous.get(key)
            return x if type(x) is int and 0 <= x < 2**32 else 0
        # Measured exposed cold wait is a lower bound. Retain a prior
        # for interrupted issue and for histograms with very few misses.
        if misses and counter("cold_cycles"):
            exposed = counter("cold_cycles") / (200*misses)
            price = .5*(price + min(.5, max(.05, exposed)))
        # A changed assignment rebuilds PS trees and invalidates the
        # command list. Include the extra restore work after heavy repair.
        change = 1.25*len(program.order)
        if counter("service_cycles") and previous.get("reused") is True:
            change += min(.18*counter("restored"), counter("load_us")*2)
    fill = [550+.26*n for n in program.sizes]
    savings = [price*x-f for x,f in zip(predicted, fill)]
    ranked = sorted(range(len(savings)), key=lambda i: (savings[i], predicted[i]), reverse=True)
    pins = [i for i in ranked[:program.pin_limit] if savings[i]>0] or [program.hot]
    if not previous and total*price > 10*sum(fill[i] for i in program.pins):
        # MFK predicts firings, not rejected proposals. For long runs
        # reserve up to four active banks until a histogram is available.
        pins = [i for k,i in enumerate(program.pins) if (k<4 and predicted[i]>0) or savings[i]>0] or pins
        source = "mfk-conservative"
    if current:
        gain = sum(savings[i] for i in pins) - sum(savings[i] for i in current)
        if gain <= change:
            source = "reuse" if set(pins)!=set(current) else source
            pins = current
    return dict(pins=pins, source=source, savings_us=savings, change_cost_us=change,
                miss_us=price, fill_us=fill)


def residency(program, slots):
    """Price each fill against saved replays, then revise from actual proposals."""
    if not 1 <= slots <= 16:
        raise ValueError("expected 1..16 slots")
    previous = observed(program, slots)
    weights = program.plan["residency"]["weights"]
    if previous is not None:
        predicted = previous["counts"]
        source = "proposals"
    elif program.plan["pilot"]["mode"] == "diag":
        # MFK estimates firings. A channel with very few firings can still have
        # substantial proposal traffic under a shared upper bound. Reserve extra
        # cache space on long runs, then let the measured histogram take over.
        predicted = [slots*w for w in weights]
        source = "mfk"
    else:
        return dict(pins=program.pins, source="topology", savings_us=[])
    if program.variant in images.BURST_IMAGES:
        return _burst_residency(program, previous, predicted, source)
    # ZC706 v12 measured ~1.5 ms for 4095 left sums, ~0.8 us/descriptor,
    # and ~2.1 us per replay. Retain at least one block for a live model.
    savings = [2.1*x - (1500 + 0.8*size) for x,size in zip(predicted, program.sizes)]
    ranked = sorted(range(len(savings)), key=lambda i: (savings[i], weights[i]), reverse=True)
    if source == "mfk" and sum(predicted)*2.1 > 100*sum(1500+0.8*program.sizes[i] for i in program.pins):
        # Keep the proven four-block policy. Fill the extra v16 bank
        # only when its predicted traffic covers the setup cost.
        pins = [b for i,b in enumerate(program.pins) if i<4 or savings[b]>0]
        source = "mfk-conservative"
    else:
        pins = [i for i in ranked[:program.pin_limit] if savings[i]>0] or [program.hot]
    change_cost = 0.
    if previous is not None and not previous["cold_refreshes"]:
        # v13 can skip rebuilding PS tables only if the assignment is
        # unchanged and the preceding job did not refresh a cold subtree.
        # Recovering an extra ~17 ms on 24,388 reactions dominates a
        # speculative saving of a few ms from evicting a low-traffic pin.
        current = previous["pins"]
        change_cost = 0.70*len(program.order)
        gain = sum(savings[i] for i in pins) - sum(savings[i] for i in current)
        if gain <= change_cost:
            if set(pins) != set(current):
                source = "reuse"
            pins = current
    return dict(pins=pins, source=source, savings_us=savings, change_cost_us=change_cost)
