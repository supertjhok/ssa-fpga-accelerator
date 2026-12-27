"""The 10G transport (ssafpga/net.py) against an emulated board: the mailbox protocol of
stage3/rtl/ssa_net_mbox.sv over a local UDP socket, with lost packets, plus a stand-in for the ARM
job server (stage3/arm/ssajob.c) that answers jobs with known moments."""
import socket
import struct
import threading
import time

import numpy as np
import pytest

from ssafpga import net


class FakeBoard(threading.Thread):
    def __init__(self, drop_every: int = 0):
        super().__init__(daemon=True)
        self.sock = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
        self.sock.bind(("127.0.0.1", 0))
        self.sock.settimeout(0.05)
        self.port = self.sock.getsockname()[1]
        self.mem = bytearray(net.MBOX)
        self.drop_every, self.n = drop_every, 0
        self.stop = False
        struct.pack_into("<I", self.mem, net.A_BOOT, net.BOOT_MAGIC)

    def job(self):
        """the ARM's side: a job of nsp species and B batches; batch b, species i: n = 10, mean = b + i"""
        magic, seq = struct.unpack_from("<II", self.mem, net.A_CMD)
        done, = struct.unpack_from("<I", self.mem, net.A_STATE)
        if magic != net.JOB_MAGIC or seq == done:
            return
        pw, nsp, cb, B = struct.unpack_from("<4I", self.mem, net.A_JOB)
        prog = struct.unpack_from(f"<{pw}I", self.mem, net.A_PROG)
        out = [0x4D, sum(prog) & 0xFFFFFFFF, 0]                       # a "mark" carrying a checksum
        struct.pack_into(f"<{len(out)}I", self.mem, net.A_OUT, *out)
        mom = np.zeros((B, nsp, 5))
        for b in range(B):
            for i in range(nsp):
                mom[b, i] = (10, b + i, 2.0, 0.0, 12.0)
        self.mem[net.A_MOM:net.A_MOM + mom.size * 8] = mom.astype("<f8").tobytes()
        struct.pack_into("<11I", self.mem, net.A_RES, len(out), 10 * B, 0, 0, 0, 1000, 0, 400_000, 0, 800_000, 0)
        struct.pack_into("<II", self.mem, net.A_STATE, seq, net.ST_DONE)

    def run(self):
        while not self.stop:
            try:
                pkt, src = self.sock.recvfrom(65536)
            except socket.timeout:
                continue
            self.n += 1
            if self.drop_every and self.n % self.drop_every == 0:
                continue                                              # lost on the way in
            magic, op, _, seq, addr, ln = struct.unpack_from("<HBBIII", pkt)
            if magic != net.MAGIC:
                continue
            status, data = 0, b""
            ok = addr % 8 == 0 and ln % 8 == 0 and addr + ln <= net.MBOX
            if op == net.OP_WRITE and ok:
                self.mem[addr:addr + ln] = pkt[16:16 + ln]
                self.job()
            elif op == net.OP_READ and ok and ln <= 8192:
                data = bytes(self.mem[addr:addr + ln])
            elif op == net.OP_INFO:
                data = struct.pack("<IIII", 0x55A10A10, net.MBOX, 10, 16 << 16 | 16)
            else:
                status = 1
            self.sock.sendto(struct.pack("<HBBIII", net.MAGIC, op | 0x80, status, seq, addr, ln) + data, src)


@pytest.fixture
def board(monkeypatch):
    b = FakeBoard(drop_every=7)
    monkeypatch.setattr(net, "PORT", b.port)
    b.start()
    yield b
    b.stop = True
    b.join()


def test_info_write_read_with_losses(board):
    link = net.Link("127.0.0.1", timeout=0.05)
    assert link.info() == dict(image_id=0x55A10A10, mbox_bytes=1 << 18, lanes=10, M=16, N=16)
    blob = np.random.default_rng(1).integers(0, 256, 20000, dtype=np.uint8).tobytes()
    link.write(0x20000, blob)
    assert link.read(0x20000, len(blob)) == blob
    assert link.retries > 0                                            # some requests were lost and repeated
    with pytest.raises(net.NetError):
        link.read(net.MBOX - 8, 16)                                    # out of range: refused, not retried


def test_resend_waits_grow_and_total_time_is_kept(monkeypatch):
    """No reply: short first wait, doubled up to the timeout, and given up after tries x timeout."""
    quiet = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)          # receives, never answers
    quiet.bind(("127.0.0.1", 0))
    monkeypatch.setattr(net, "PORT", quiet.getsockname()[1])
    monkeypatch.setattr(net.Link, "FIRST_WAIT", 0.02)
    link = net.Link("127.0.0.1", timeout=0.08, tries=4)
    t0 = time.perf_counter()
    with pytest.raises(net.NetError, match="no reply"):
        link.info()
    took = time.perf_counter() - t0
    assert 0.31 < took < 0.6                                          # 4 x 0.08 s
    assert 5 <= link.requests <= 6                                    # 20, 40, 80, 80, 80, (20) ms
    assert link.retries == link.requests - 1
    quiet.close()


def test_refused_requests_stop_after_tries(monkeypatch):
    link = net.Link("127.0.0.1", timeout=5.0, tries=3)

    class Refused:
        sent = 0

        def sendto(self, *a):
            self.sent += 1

        def settimeout(self, t):
            pass

        def recvfrom(self, n):
            raise ConnectionResetError
    link.sock.close()
    link.sock = Refused()
    with pytest.raises(net.NetError, match="3 tries"):
        link.info()
    assert link.sock.sent == 3


def test_lost_reply_costs_the_first_wait_only(board):
    link = net.Link("127.0.0.1")                                      # the default 0.25 s timeout
    slow = 0.0
    for _ in range(20):
        t0 = time.perf_counter()
        link.info()
        slow = max(slow, time.perf_counter() - t0)
    assert link.retries > 0 and slow < 0.15


def test_job_round_trip(board):
    link = net.Link("127.0.0.1", timeout=0.05)
    assert net.serving(link)
    prog = list(range(1, 3001))
    r = net.run_job(link, prog, nsp=3, cb=17, batches=4, poll=0.001)
    assert r.status == net.ST_DONE and r.records == 40 and r.events == 1000
    assert r.out == [0x4D, sum(prog) & 0xFFFFFFFF, 0]                  # the program arrived whole
    assert r.mom.shape == (4, 3, 5) and r.mom[3, 2, 1] == 5
    assert r.drain_s == pytest.approx(1e-3) and r.job_s == pytest.approx(2e-3)
    r2 = net.run_job(link, prog[:10], nsp=1, cb=17, batches=2, poll=0.001)   # the next sequence number
    assert r2.status == net.ST_DONE and r2.records == 20


def test_encode():
    assert net.encode(["W 1 ff", "M", "S 3ff 12"]) == [1, 1, 0xFF, 5, 9, 0x3FF, 0x12]


def test_a_network_port_that_is_down_is_a_board_that_does_not_answer():
    """Without an image the 10G port is down, and Windows refuses to send at all."""
    link = net.Link("127.0.0.1", timeout=0.02, tries=3)
    sent = []

    class Down:
        def sendto(self, *a):
            sent.append(a)
            raise OSError(10051, "unreachable network")

        def close(self):
            pass

    link.sock.close()
    link.sock = Down()
    assert not net.serving(link) and len(sent) >= 2
    with pytest.raises(net.NetError, match="no reply.*unreachable network"):
        link.info()
