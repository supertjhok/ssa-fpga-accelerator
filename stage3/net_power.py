"""Board power while the 10G job server runs: pwrmon1 (stage3/arm/pwrmon1.c) on ARM core 1 logs the UCD90120A's
PL rails (stage3/pwr.py) into its DDR ring; ssajob keeps serving jobs on core 0 (their memory does not
overlap: pwrmon1 sits at 0x0100_0000 with its block at 0x0F00_0000).

    log = PowerLog(period_us=20000); log.start()    # over JTAG; core 1's boot restarts the global timer
    ... jobs (net.run_job: JobResult.start_ticks, job_s) ...
    recs, modes = log.stop()                          # over JTAG
    pwr.window(recs, modes, t0, t1)                   # per rail and total, for global-timer ticks t0 .. t1

Start the log before the jobs to be measured (core 1's boot zeroes the shared global timer, so the ticks of
jobs that ran before it are not comparable). The PS rails (ARM cores, PS DDR) are not on the UCD: a
whole-board figure needs a meter on the 12 V input.
"""
from __future__ import annotations

import struct
import subprocess
import time

import pwr
import run_board as RB


class PowerLog:
    def __init__(self, period_us: int = 20000):
        self.period_us = period_us

    def _xsdb(self, tcl: str, name: str) -> str:
        RB.WORK.mkdir(parents=True, exist_ok=True)
        f = RB.WORK / name
        f.write_text(tcl)
        r = subprocess.run([RB.XSDB, str(f)], capture_output=True, text=True)
        (RB.WORK / (name + ".log")).write_text(r.stdout + r.stderr)
        return r.stdout + r.stderr

    def start(self, wait_s: float = 10.0) -> None:
        ctrl = RB.WORK / "pwr_ctrl.bin"
        RB.WORK.mkdir(parents=True, exist_ok=True)
        ctrl.write_bytes(pwr.ctrl_bytes(list(pwr.RAILS), self.period_us))
        polls = int(wait_s / 0.2)
        log = self._xsdb(f"""connect
targets -set -nocase -filter {{name =~ "*A9*#1"}}
catch {{stop}}
rst -processor
dow -data {ctrl.as_posix()} {pwr.CTRL:#x}
dow {RB.ELF1.as_posix()}
con
set st 0
for {{set i 0}} {{$i < {polls}}} {{incr i}} {{
    after 200
    if {{[catch {{set st [mrd -force -value {pwr.CTRL + 32:#x}]}}]}} {{ continue }}
    if {{$st == 2}} break
}}
puts "PWRSTATUS $st"
disconnect
""", "pwr_start.tcl")
        if "PWRSTATUS 2" not in log:
            raise RuntimeError("the power monitor did not start:\n" + log[-2000:])
        self.t_start = time.time()

    def stop(self) -> tuple[list, list[int], dict]:
        """Stop logging; the records (pwr.parse_ring), the rails' VOUT modes and the control block."""
        out, ring = RB.WORK / "pwr_ctrl_out.bin", RB.WORK / "pwr_ring.bin"
        for f in (out, ring):
            f.unlink(missing_ok=True)
        self._xsdb(f"""connect
targets -set -nocase -filter {{name =~ "*A9*#1"}}
mwr -force {pwr.CTRL + 4:#x} 0
after 300
mrd -force -bin -file {out.as_posix()} {pwr.CTRL:#x} {struct.calcsize(pwr.CTRL_FMT) // 4}
set ps [mrd -force -value {pwr.CTRL + 40:#x}]
puts "PWRSEQ $ps"
if {{$ps > 0}} {{ mrd -force -bin -file {ring.as_posix()} {pwr.RING:#x} [expr {{$ps * 16}}] }}
catch {{stop}}
disconnect
""", "pwr_stop.tcl")
        ctl = pwr.parse_ctrl(out.read_bytes())
        recs = pwr.parse_ring(ring.read_bytes()) if ring.exists() else []
        return recs, ctl["scan_mode"], ctl
