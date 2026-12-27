"""The board over 10G Ethernet: jobs in, statistics out (images with ssa_net, stage3/rtl).

The image carries a 256 KiB mailbox that the PC reads and writes over UDP (169.254.241.2, port
1234; stage3/rtl/ssa_net_mbox.sv) and the ARM job server (stage3/arm/ssajob.c) polls. JTAG is used
only to load the image and start the job server, once per board session; after that a job costs a
few UDP round trips plus the lanes' own run time.

    link = Link()                      # UDP
    link.info()                        # image id, lanes, lane size
    bring_up(image_dir)                # program + start the job server if the board is not serving
    res = run_job(link, words, nsp=..., cb=17, batches=32)
"""
from __future__ import annotations

import math
import os
import socket
import struct
import subprocess
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import config

BOARD_IP = os.environ.get("SSA_NET_IP", "169.254.241.2")
PORT = 1234
MAGIC = 0x55A5
OP_WRITE, OP_READ, OP_INFO = 1, 2, 3
MBOX = 1 << 18
JOB_MAGIC, BOOT_MAGIC = 0x4A4F4231, 0x55A0B007
ST_IDLE, ST_RUNNING, ST_DONE, ST_ERROR = 0, 1, 0x600D, 0xE0
A_VERSION = 0x18
A_CMD, A_STATE, A_BOOT, A_JOB, A_RES, A_MOM, A_OUT, A_PROG = 0x0, 0x8, 0x10, 0x20, 0x100, 0x1000, 0x6000, 0x10000
PROG_MAX_W = (MBOX - A_PROG) // 4
GT_HZ = 400e6
# bus-program op letters (stage2/host.py) -> ARM op codes and argument counts (ssarun.c, ssajob.c)
OPS = {"W": (1, 2), "R": (2, 1), "P": (3, 3), "N": (4, 1), "M": (5, 0), "Q": (6, 2), "D": (7, 2), "H": (8, 2),
       "S": (9, 2)}


class NetError(RuntimeError):
    pass


class Link:
    """Request/reply over UDP. Every request is idempotent, so a lost reply is simply asked again.

    The first wait is short and each further one twice as long, up to `timeout`; a request is given up
    after tries x timeout, as with a constant wait. The mailbox answers from the fabric, not the ARM, so
    a running job does not delay it: 50 us (median), 16 ms at worst in 133,000 requests, and 18 ms with
    every CPU thread of the PC busy. A resend that was not needed is harmless (its late reply is skipped)."""

    FIRST_WAIT = 0.04

    def __init__(self, ip: str = BOARD_IP, timeout: float = 0.25, tries: int = 8, chunk: int | None = None):
        self.addr = (ip, PORT)
        self.tries = tries
        # payload per datagram: 1448 B fits a 1500 B MTU; 8192 B with jumbo frames (SSA_NET_CHUNK=8192)
        self.chunk = chunk or int(os.environ.get("SSA_NET_CHUNK", "1448"))
        self.sock = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
        self.sock.setsockopt(socket.SOL_SOCKET, socket.SO_RCVBUF, 1 << 22)
        local = os.environ.get("SSA_NET_LOCAL")
        self.sock.bind((local or "0.0.0.0", 0))
        self.timeout = timeout
        self.seq = int(time.time() * 1000) & 0xFFFFFFFF
        self.requests = self.retries = 0

    def close(self) -> None:
        self.sock.close()

    def _req(self, op: int, addr: int, length: int, data: bytes = b"") -> bytes:
        self.seq = (self.seq + 1) & 0xFFFFFFFF
        pkt = struct.pack("<HBBIII", MAGIC, op, 0, self.seq, addr, length) + data
        give_up = time.perf_counter() + self.tries * self.timeout
        wait, k, refused, down = min(self.FIRST_WAIT, self.timeout), 0, 0, None
        while k == 0 or (time.perf_counter() < give_up and refused < self.tries):
            self.requests += 1
            self.retries += k > 0
            try:
                self.sock.sendto(pkt, self.addr)
                down = None
            except OSError as e:                     # no route: the port is down until an image is loaded
                down = e
            deadline = min(time.perf_counter() + wait, give_up)
            wait, k = min(2 * wait, self.timeout), k + 1
            if down:
                time.sleep(max(0.0, deadline - time.perf_counter()))
                continue
            while True:
                left = deadline - time.perf_counter()
                if left <= 0:
                    break
                self.sock.settimeout(left)
                try:
                    rep, src = self.sock.recvfrom(65536)
                except socket.timeout:
                    break
                except ConnectionResetError:         # nothing listens there: do not wait, and stop after `tries`
                    refused += 1
                    break
                if len(rep) < 16:
                    continue
                magic, rop, status, seq, raddr, rlen = struct.unpack_from("<HBBIII", rep)
                if magic != MAGIC or seq != self.seq or rop != (op | 0x80):
                    continue                     # a late reply to an earlier try
                if status:
                    raise NetError(f"board refused op {op} at {addr:#x} len {length} (status {status})")
                return rep[16:]
        raise NetError(f"no reply from {self.addr[0]} (op {op}, {k} tries)" + (f": {down}" if down else ""))

    def info(self) -> dict:
        d = self._req(OP_INFO, 0, 0)
        image_id, mbox, L, mn = struct.unpack("<IIII", d[:16])
        return dict(image_id=image_id, mbox_bytes=mbox, lanes=L, M=mn >> 16, N=mn & 0xFFFF)

    def write(self, addr: int, data: bytes) -> None:
        data = data + b"\0" * (-len(data) % 8)
        step = self.chunk - self.chunk % 8
        for o in range(0, len(data), step):
            part = data[o:o + step]
            self._req(OP_WRITE, addr + o, len(part), part)

    def read(self, addr: int, n: int) -> bytes:
        n8 = n + (-n % 8)
        step = self.chunk - self.chunk % 8
        out = bytearray()
        for o in range(0, n8, step):
            k = min(step, n8 - o)
            d = self._req(OP_READ, addr + o, k)
            if len(d) != k:
                raise NetError(f"short read at {addr + o:#x}: {len(d)} of {k} bytes")
            out += d
        return bytes(out[:n])

    def words(self, addr: int, n: int) -> list[int]:
        return list(struct.unpack(f"<{n}I", self.read(addr, 4 * n)))


def encode(ops: list[str]) -> list[int]:
    """A host.Program's ops as the ARM's program words."""
    words = []
    for line in ops:
        t = line.split()
        if t[0] == "T":                       # the timeline drain: variable length (ssajob.c op 10)
            words += [10, *(int(x, 16) for x in t[1:])]
            continue
        if t[0] == "X":                       # a voxel ensemble: variable length (ssajob.c op 11)
            words += [11, *(int(x, 16) for x in t[1:])]
            continue
        code, nargs = OPS[t[0]]
        args = [int(x, 16) for x in t[1:]]
        assert len(args) == nargs, line
        words += [code, *args]
    return words


@dataclass
class JobResult:
    status: int
    records: int
    flagged: int
    events: int
    drain_s: float                    # the moment drain (lanes running .. all records read)
    job_s: float                      # the ARM's whole job, program copy included
    wall_s: float                     # the PC's, request to results
    out: list[int]
    mom: np.ndarray | None            # [batch, value, 5]: n, mean, M2, M3, M4
    err: tuple[int, int] = (0, 0)
    udp: dict = field(default_factory=dict)
    start_ticks: int = 0              # the job's start on the global timer (job server version >= 3)


def serving(link: Link) -> bool:
    try:
        return link.words(A_BOOT, 1)[0] == BOOT_MAGIC
    except NetError:
        return False


def run_job(link: Link, prog_words: list[int], nsp: int = 0, cb: int = 17, batches: int = 32,
            timeout: float = 1800.0, poll: float = 0.02, nval: int = 0) -> JobResult:
    """poll: the longest wait between status reads; short jobs are polled faster (from 1 ms).
    nval: moments per batch (0: nsp; timeline: grid points x (species + observables))."""
    if len(prog_words) > PROG_MAX_W:
        raise NetError(f"program of {len(prog_words)} words; the mailbox holds {PROG_MAX_W}")
    t0 = time.perf_counter()
    r0, q0 = link.requests, link.retries
    seq = (link.words(A_CMD, 2)[1] + 1) & 0xFFFFFFFF
    link.write(A_PROG, struct.pack(f"<{len(prog_words)}I", *prog_words))
    link.write(A_JOB, struct.pack("<8I", len(prog_words), nsp, cb, batches, 0, nval, 0, 0))
    link.write(A_CMD, struct.pack("<II", JOB_MAGIC, seq))
    while True:
        done, status = link.words(A_STATE, 2)
        if done == seq and status in (ST_DONE, ST_ERROR):
            break
        if time.perf_counter() - t0 > timeout:
            raise NetError(f"job {seq} still running after {timeout:.0f} s (status {status:#x})")
        time.sleep(min(poll, max(0.001, (time.perf_counter() - t0) / 20)))
    res = link.words(A_RES, 14)
    nout, records, ec, epc, flagged = res[:5]
    events = res[5] | res[6] << 32
    drain = (res[7] | res[8] << 32) / GT_HZ
    job = (res[9] | res[10] << 32) / GT_HZ
    out = link.words(A_OUT, nout) if nout else []
    mom = None
    if status == ST_DONE and nsp:
        nv = nval or nsp
        at = res[11] or A_MOM                # an older job server: always A_MOM
        mom = np.frombuffer(link.read(at, batches * nv * 40), dtype="<f8").reshape(batches, nv, 5).copy()
    return JobResult(status, records, flagged, events, drain, job, time.perf_counter() - t0, out, mom,
                     (ec, epc), dict(requests=link.requests - r0, retries=link.retries - q0), res[12] | res[13] << 32)


# ---- bring-up over JTAG (once per board session) -----------------------------------------------------

jtag_done = -math.inf              # when this process last finished a bring-up (time.monotonic)


def bring_up(image: Path, link: Link | None = None, program: bool = True, wait_s: float = 30.0) -> dict:
    """Load the image (program=True) and start the job server on ARM core 0, then wait until it
    answers over UDP. The 10G link needs about a second after the image loads (Si5324, GT reset)."""
    from . import hw
    vitis = config.vitis_bin()
    xsdb = str(vitis / "xsdb.bat")
    from . import images
    if image.parent == images.store():
        images.verify(image)
    elf = images.server(image)
    if not elf.exists():
        raise NetError(f"no job server {elf}: build it with vitis -s stage3/arm/mk_ssarun.py")
    work = config.arm_work() / "run"
    work.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    if program:
        hw.program_image(image / "ssa_zc706.bit")
    ps7 = (image / "ssa_zc706_ps7_init.tcl").as_posix()
    tcl = f"""connect
# The fabric can appear several seconds before the APU on a fresh hw_server.
for {{set i 0}} {{$i < 40}} {{incr i}} {{
    if {{![catch {{targets -set -nocase -filter {{name =~ "*A9*#1"}}}}]}} break
    after 250
}}
targets -set -nocase -filter {{name =~ "*A9*#1"}}
catch {{stop}}
targets -set -nocase -filter {{name =~ "*A9*#0"}}
catch {{stop}}
rst -processor
mwr -force 0xF8F027FC 0xFFFF
while {{[mrd -force -value 0xF8F027FC] != 0}} {{}}
mwr -force 0xF8F02730 0
source {ps7}
ps7_init
ps7_post_config
dow {elf.as_posix()}
con
puts SSAJOB_STARTED
disconnect
"""
    (work / "start_ssajob.tcl").write_text(tcl)
    global jtag_done
    r = subprocess.run([xsdb, str(work / "start_ssajob.tcl")], capture_output=True, text=True)
    jtag_done = time.monotonic()
    if "SSAJOB_STARTED" not in r.stdout:
        raise NetError("starting the job server failed:\n" + (r.stdout + r.stderr)[-3000:])
    t1 = time.perf_counter()
    own = link is None
    link = link or Link()
    try:
        while not serving(link):
            if time.perf_counter() - t1 > wait_s:
                raise NetError(f"the job server does not answer over UDP after {wait_s:.0f} s "
                               "(link down? check LED 3 and the PC's 10G adapter)")
            time.sleep(0.2)
        info = link.info()
    finally:
        if own:
            link.close()
    info.update(bring_up_s=time.perf_counter() - t0, start_s=t1 - t0)
    return info
