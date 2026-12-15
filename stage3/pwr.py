"""Board power from the ZC706's UCD90120A, logged by pwrmon1.c on ARM core 1.

Decoding and rail list from FDFD_PE boards/zc706/arm/pwrmon/run_pwrmon.py (PMBus 1.1: VOUT is
linear16 with the exponent in VOUT_MODE[4:0]; IOUT is linear11). The rails that report current:
VCCINT (PL core; on the ZC706 it also feeds VCCBRAM), VCCAUX, VCC1V5_PL, VADJ, VCC3V3. The PS rails
(and so the ARM cores and PS DDR) are not on this controller: a whole-board figure needs a meter on
the 12 V input.
"""
from __future__ import annotations

import struct

import numpy as np

CTRL = 0x0F000000
RING = 0x0F100000
MAGIC = 0xA5A5B0B0
NPAGE = 12
CTRL_FMT = "<4I12BI4I48IQ4I"
REC_FMT = "<Q2I12H12H"
REC_SIZE = 64
RAILS = {0: "VCCINT", 1: "VCCAUX", 2: "VCC1V5_PL", 3: "VADJ", 4: "VCC3V3"}
ST_DONE = 2989


def lin11(w: int) -> float:
    e = (w >> 11) & 0x1F
    m = w & 0x7FF
    e = e - 32 if e > 15 else e
    m = m - 2048 if m > 1023 else m
    return m * 2.0 ** e


def lin16(w: int, mode: int) -> float:
    e = mode & 0x1F
    e = e - 32 if e > 15 else e
    return w * 2.0 ** e


def ctrl_bytes(pages: list[int], period_us: int) -> bytes:
    pg = list(pages) + [0] * (NPAGE - len(pages))
    return struct.pack(CTRL_FMT, MAGIC, 1, len(pages), period_us, *pg, 0,
                       0, 0, 0, 0, *([0] * 48), 0, 0, 0, 0, 0)


def parse_ctrl(b: bytes) -> dict:
    v = struct.unpack(CTRL_FMT, b)
    return {"cmd": v[1], "status": v[17], "err": v[18], "seq": v[19], "sweeps_failed": v[20],
            "scan_mode": list(v[21:33]), "scan_vout": list(v[33:45]), "scan_iout": list(v[45:57]),
            "scan_st": list(v[57:69]), "t_start": v[69], "timer_hz": v[70], "ring_n": v[71]}


def parse_ring(b: bytes) -> list[tuple]:
    return [struct.unpack_from(REC_FMT, b, i * REC_SIZE) for i in range(len(b) // REC_SIZE)]


def window(recs: list[tuple], modes: list[int], t0: int, t1: int) -> dict:
    """Mean voltage, current and power per rail over the records with t0 <= t < t1 (global timer
    ticks); sweeps with a failed read are dropped."""
    inside = [r for r in recs if t0 <= r[0] < t1]
    good = [r for r in inside if r[2] == 0]
    out = {"records": len(inside), "bad_records": len(inside) - len(good)}
    if not good:
        return out
    tot = np.zeros(len(good))
    for p, name in RAILS.items():
        v = np.array([lin16(r[3 + p], modes[p]) for r in good])
        i = np.array([lin11(r[3 + NPAGE + p]) for r in good])
        out[name] = {"v": round(float(v.mean()), 4), "a": round(float(i.mean()), 4),
                     "w": round(float((v * i).mean()), 4)}
        tot += v * i
    out["total_w"] = round(float(tot.mean()), 3)
    out["total_w_p05_p95"] = [round(float(np.percentile(tot, 5)), 3), round(float(np.percentile(tot, 95)), 3)]
    return out
