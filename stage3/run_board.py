#!/usr/bin/env python3
"""Run lanes on the ZC706 and check them bit for bit against the C copy.

The same bus program as the simulation (stage2/sim_top.py build_program) is encoded, written into
PS DDR over JTAG with a control block, and executed by the ARM runner (stage3/arm/ssarun.c) on
core 0. The PC then only polls a status word until the ARM reports DONE, reads the output buffer
back and checks it with sim_top.check: identity registers, the refused command (ERR), and every
slot (batch) or every record (refill) of every lane against stage1/c/lane_a.exe.

Usage:
    python stage3/run_board.py --size 16 16 MODEL:T[:SEED[:FIRST]] ... [--refill N] [--program]
        [--image stage3/build/img_10x16x16] [--lanes 10]
"""
from __future__ import annotations

import argparse
import json
import os
import struct
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "stage2"))
import host  # noqa: E402
import pwr  # noqa: E402
import sim_top  # noqa: E402
from ssa_model.lane_a import LaneConfig  # noqa: E402

VIVADO = os.path.join(os.environ.get("SSA_VIVADO_BIN", "C:/AMDDesignTools/2026.1/Vivado/bin"), "vivado.bat")
XSDB = os.path.join(os.environ.get("SSA_VITIS_BIN", "C:/AMDDesignTools/2026.1/Vitis/bin"), "xsdb.bat")
ARM_WORK = Path(os.environ.get("SSA_ARM_WORK", "C:/temp/ssa_arm"))
ELF = ARM_WORK / "ws/ssarun/build/ssarun.elf"
ELF1 = ARM_WORK / "ws/pwrmon1/build/pwrmon1.elf"
WORK = ARM_WORK / "run"
CTRL, PROG, OUT = 0x01F00000, 0x02000000, 0x08000000
OUT_CAP = 0x04000000 // 4                     # 64 MiB of output
MAGIC = 0x55A0C0DE
ST_DONE, ST_ERROR = 0x600D, 0xE0
CTRL_FMT = "<16I"
PL_HZ, GT_HZ = 200e6, 400e6

OPS = {"W": (1, 2), "R": (2, 1), "P": (3, 3), "N": (4, 1), "M": (5, 0), "Q": (6, 2), "D": (7, 2), "H": (8, 2)}
RING = 0x10000000                             # record DMA ring (ssarun maps it outer non-cacheable)


def encode(prog: host.Program) -> list[int]:
    words = []
    for line in prog.ops:
        t = line.split()
        code, nargs = OPS[t[0]]
        args = [int(x, 16) for x in t[1:]]
        assert len(args) == nargs, line
        words += [code, *args]
    return words


def decode(words: list[int]) -> list[str]:
    """Output words -> lines in tb_top's format; marks in PL cycles."""
    lines, i = [], 0
    while i < len(words):
        tag = words[i]
        if tag == 0x52:
            lines.append(f"{words[i + 1]:03x} {words[i + 2]:08x}")
            i += 3
        elif tag == 0x4D:
            t = words[i + 1] | (words[i + 2] << 32)
            lines.append(f"M {round(t * PL_HZ / GT_HZ)}")
            i += 3
        elif tag == 0x51:
            raise ValueError("record without length")          # handled by decode_records
        else:
            raise ValueError(f"bad output tag {tag:#x} at word {i}")
    return lines


def decode_all(words: list[int], nw: int) -> list[str]:
    lines, i = [], 0
    while i < len(words):
        tag = words[i]
        if tag == 0x48:                       # hash drain summary: lane, sum (2 words), 64 counts
            lane, hs = words[i + 1], words[i + 2] | (words[i + 3] << 32)
            lines.append(f"HASH {lane} {hs} " + " ".join(map(str, words[i + 4:i + 68])))
            i += 68
        elif tag == 0x51:
            lane = words[i + 1]
            lines.append(f"REC {lane} " + " ".join(f"{w:08x}" for w in words[i + 2:i + 2 + nw]))
            i += 2 + nw
        else:
            n = 3
            lines += decode(words[i:i + n])
            i += n
    return lines


def marks_raw(words: list[int], nw: int) -> list[int]:
    """The marks' global-timer values (400 MHz), in order."""
    out, i = [], 0
    while i < len(words):
        if words[i] == 0x48:
            i += 68
        elif words[i] == 0x51:
            i += 2 + nw
        else:
            if words[i] == 0x4D:
                out.append(words[i + 1] | (words[i + 2] << 32))
            i += 3
    return out


def program_fpga(bit: Path) -> None:
    """Reset the whole Zynq (PS and PL), then load the bitstream. The system reset matters with the
    record DMA: a PL reloaded while S_AXI_HP0 is enabled can leave a partial transaction in the PS
    side of the port, after which every DMA write hangs (seen 2026-12-15 going from the 24x16 to the
    32x16 image); neither the PL reset nor ps7_init clears it."""
    WORK.mkdir(parents=True, exist_ok=True)
    (WORK / "sysrst.tcl").write_text('connect\ntargets -set -nocase -filter {name =~ "APU*"}\n'
                                     'rst -system\nafter 2000\nputs SYSRST_DONE\ndisconnect\n')
    r = subprocess.run([XSDB, str(WORK / "sysrst.tcl")], capture_output=True, text=True)
    if "SYSRST_DONE" not in r.stdout:
        sys.stdout.write(r.stdout[-2000:] + r.stderr[-2000:])
        raise SystemExit("system reset failed")
    r = subprocess.run([VIVADO, "-mode", "batch", "-nojournal", "-nolog", "-source",
                        str(HERE / "synth" / "program_zc706.tcl"), "-tclargs", str(bit)],
                       capture_output=True, text=True)
    if "SSA_ZC706_PROGRAMMED" not in r.stdout:
        sys.stdout.write(r.stdout[-3000:] + r.stderr[-2000:])
        raise SystemExit("programming failed")
    print("FPGA programmed:", bit.name)


def run_arm(ps7_init: Path, prog_words: list[int], timeout_s: float, pl_reset: bool = False,
            power_us: int = 0) -> tuple[dict, list[int], float, dict | None]:
    """Run the program on core 0; with power_us, log the UCD rails every power_us on core 1."""
    WORK.mkdir(parents=True, exist_ok=True)
    # with the power monitor: core 0 waits for its status 2 (logging), as its boot resets the global timer
    wait = (pwr.CTRL + 32, 2) if power_us else (0, 0)
    ctrl = struct.pack(CTRL_FMT, MAGIC, PROG, len(prog_words), OUT, OUT_CAP, 0, 0, 0, 0, 0, 0, *wait, 0, 0, 0)
    (WORK / "ctrl.bin").write_bytes(ctrl)
    (WORK / "prog.bin").write_bytes(struct.pack(f"<{len(prog_words)}I", *prog_words))
    (WORK / "pwr_ctrl.bin").write_bytes(pwr.ctrl_bytes(list(pwr.RAILS), power_us))
    for f in ("ctrl_out.bin", "out.bin", "pwr_ctrl_out.bin", "pwr_ring.bin"):
        (WORK / f).unlink(missing_ok=True)
    pw_load = pw_start = pw_stop = ""
    if power_us:
        pw_load = f"""dow -data {(WORK / 'pwr_ctrl.bin').as_posix()} {pwr.CTRL:#x}
"""
        # core 1 maps its block non-cacheable: push everything written so far out of the L2 to DDR
        pw_start = f"""after 300
targets -set -nocase -filter {{name =~ "*A9*#1"}}
rst -processor
dow {ELF1.as_posix()}
con
targets -set -nocase -filter {{name =~ "*A9*#0"}}
"""
        pw_stop = f"""mwr -force {pwr.CTRL + 4:#x} 0
after 300
mrd -force -bin -file {(WORK / 'pwr_ctrl_out.bin').as_posix()} {pwr.CTRL:#x} {struct.calcsize(pwr.CTRL_FMT) // 4}
set ps [mrd -force -value {pwr.CTRL + 40:#x}]
puts "PWRSEQ $ps"
if {{$ps > 0}} {{ mrd -force -bin -file {(WORK / 'pwr_ring.bin').as_posix()} {pwr.RING:#x} [expr {{$ps * 16}}] }}
"""
    polls = int(timeout_s / 0.5)
    plreset = """# reset the PL (FCLK_RESET0 through proc_sys_reset)
mwr -force 0xF8000008 0xDF0D
mwr -force 0xF8000240 0xF
after 10
mwr -force 0xF8000240 0
after 10
""" if pl_reset else ""
    tcl = f"""
connect
# A fresh hw_server can expose the fabric before it discovers the APU.
# Wait here, before either core is touched, so no job is ever replayed.
for {{set i 0}} {{$i < 40}} {{incr i}} {{
    if {{![catch {{targets -set -nocase -filter {{name =~ "*A9*#1"}}}}]}} break
    after 250
}}
targets -set -nocase -filter {{name =~ "*A9*#1"}}
catch {{stop}}
targets -set -nocase -filter {{name =~ "*A9*#0"}}
catch {{stop}}
rst -processor
# clean and invalidate the PL310 L2 (it survives a core reset; see FDFD_PE arm/pstest)
mwr -force 0xF8F027FC 0xFFFF
while {{[mrd -force -value 0xF8F027FC] != 0}} {{}}
mwr -force 0xF8F02730 0
source {ps7_init.as_posix()}
ps7_init
ps7_post_config
{plreset}dow -data {(WORK / 'ctrl.bin').as_posix()} {CTRL:#x}
dow -data {(WORK / 'prog.bin').as_posix()} {PROG:#x}
{pw_load}mwr -force 0xF8F027FC 0xFFFF
while {{[mrd -force -value 0xF8F027FC] != 0}} {{}}
mwr -force 0xF8F02730 0
dow {ELF.as_posix()}
puts "START [clock milliseconds]"
con
{pw_start}set st 0
for {{set i 0}} {{$i < {polls}}} {{incr i}} {{
    after 500
    if {{[catch {{set st [mrd -force -value [expr {{{CTRL:#x} + 20}}]]}}]}} {{ continue }}
    if {{$st == {ST_DONE} || $st == {ST_ERROR}}} break
}}
puts "END [clock milliseconds]"
{pw_stop}catch {{stop}}
puts "STATUS $st"
mrd -bin -file {(WORK / 'ctrl_out.bin').as_posix()} {CTRL:#x} 16
set n [mrd -force -value [expr {{{CTRL:#x} + 24}}]]
puts "OUTWORDS $n"
if {{$n > 0}} {{ mrd -bin -file {(WORK / 'out.bin').as_posix()} {OUT:#x} $n }}
disconnect
"""
    (WORK / "run.tcl").write_text(tcl)
    t0 = time.time()
    p = subprocess.run([XSDB, str(WORK / "run.tcl")], capture_output=True, text=True)
    log = p.stdout + p.stderr
    (WORK / "xsdb.log").write_text(log)
    if not (WORK / "ctrl_out.bin").exists():
        raise RuntimeError("XSDB did not return a control block:\n" + log[-2000:])
    v = struct.unpack(CTRL_FMT, (WORK / "ctrl_out.bin").read_bytes())
    names = "magic prog_addr prog_words out_addr out_cap status out_words err_code err_pc records".split()
    ctl = dict(zip(names, v))
    words = []
    if (WORK / "out.bin").exists():
        b = (WORK / "out.bin").read_bytes()
        words = list(struct.unpack(f"<{len(b) // 4}I", b))
    ms = [int(l.split()[1]) for l in log.splitlines() if l.startswith(("START", "END"))]
    wall = (ms[1] - ms[0]) / 1000 if len(ms) == 2 else float("nan")
    print(f"xsdb session {time.time() - t0:.1f} s; ARM status {ctl['status']:#x}, {ctl['out_words']} output words, "
          f"{ctl['records']} records" + (f", error {ctl['err_code']} at program word {ctl['err_pc']}"
                                         if ctl["status"] != ST_DONE else ""))
    pw = None
    if power_us and (WORK / "pwr_ctrl_out.bin").exists():
        pw = pwr.parse_ctrl((WORK / "pwr_ctrl_out.bin").read_bytes())
        pw["recs"] = pwr.parse_ring((WORK / "pwr_ring.bin").read_bytes()) if (WORK / "pwr_ring.bin").exists() else []
        print(f"power monitor: status {pw['status']}, {len(pw['recs'])} records, {pw['sweeps_failed']} failed sweeps")
    return ctl, words, wall, pw


def main() -> int:
    if sys.argv[1:2] == ["--program-only"]:          # load a bitstream (after a Zynq reset), nothing else
        program_fpga(Path(sys.argv[2]))
        return 0
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("lane", nargs="+", help="MODEL:T[:SEED[:FIRST]] per lane")
    ap.add_argument("--size", nargs=2, type=int, required=True, metavar=("M", "N"))
    ap.add_argument("--lanes", type=int, default=10, help="lanes in the image")
    ap.add_argument("--refill", type=int, default=0)
    ap.add_argument("--dma", type=int, default=0, metavar="LOG2",
                    help="refill records through the record DMA into a 2^LOG2-byte ring at 0x1000_0000 "
                         "(<= 24); default: the ARM drains them over the register bus")
    ap.add_argument("--hash", action="store_true",
                    help="with --dma: the ARM keeps per-lane record hashes and per-slot counts only "
                         "(checked against the C copy just the same; for runs too big to read back)")
    ap.add_argument("--image", type=Path, default=HERE / "build" / "img_10x16x16")
    ap.add_argument("--program", action="store_true", help="load the bitstream first")
    ap.add_argument("--timeout", type=float, default=1800.0)
    ap.add_argument("--pl-reset", action="store_true", help="pulse FCLK_RESET0 before the run")
    ap.add_argument("--power", type=float, default=0.0, metavar="IDLE_S",
                    help="log board power on core 1 (period --power-period); the program starts with "
                         "IDLE_S seconds of idle for the baseline (core 1 needs ~3-4 s to start logging: use >= 8)")
    ap.add_argument("--power-period", type=int, default=20000, metavar="US")
    ap.add_argument("--json", type=Path, default=None)
    ap.add_argument("--no-check", action="store_true",
                    help="skip the comparison with the C copy (production runs: the supervisor's board engine); "
                         "the decoded trajectories are written to board_traj.txt either way")
    a = ap.parse_args()
    cfg = LaneConfig(count_bits=17)
    g = host.Geometry(*a.size)
    specs = sim_top.parse_specs(a.lane)
    if len(specs) > a.lanes:
        raise SystemExit(f"{len(specs)} lanes asked, the image has {a.lanes}")
    if a.program:
        program_fpga(a.image / "ssa_zc706.bit")
    if a.dma and not 7 <= a.dma <= 24:
        raise SystemExit("--dma: 7..24")
    p = sim_top.build_program(specs, g, cfg, a.lanes, a.refill, (RING, a.dma) if a.dma else None,
                              1 if a.hash else 0)
    if a.power:                                     # idle baseline: [mark, wait, mark] before it all
        pre = host.Program()
        pre.mark()
        pre.wait(int(a.power * PL_HZ))
        pre.mark()
        p.ops = pre.ops + p.ops
    ctl, words, wall, pw = run_arm(a.image / "ssa_zc706_ps7_init.tcl", encode(p), a.timeout, a.pl_reset,
                                   a.power_period if a.power else 0)
    lines = decode_all(words, g.rec_words)
    (WORK / "board_reads.txt").write_text("\n".join(lines) + "\n")
    if ctl["status"] != ST_DONE:
        return 1
    gt = marks_raw(words, g.rec_words)
    if a.power:                                     # drop the idle marks for the check
        k = [i for i, l in enumerate(lines) if l.startswith("M ")][:2]
        lines = [l for i, l in enumerate(lines) if i not in k]
    traj = []                                       # every record as a line of the C copy's traj output
    for l in lines:
        if l.startswith("REC "):
            tok = l.split()
            s = specs[int(tok[1])]
            traj.append(host.decode_record(g, [int(w, 16) for w in tok[2:]], s["first"], len(s["m"].x0))[1])
    (WORK / "board_traj.txt").write_text("\n".join(traj) + "\n")
    if a.no_check:
        rc = 0
        sim_top.LAST["events"] = sum(int(x.split()[1]) for x in traj)
        print(f"PASS (not checked): {len(traj)} records")
    else:
        rc = sim_top.check(specs, g, cfg, a.lanes, a.refill, lines)
    run_gt = gt[-2:] if not a.power else gt[2:4]
    run_s = (run_gt[1] - run_gt[0]) / GT_HZ
    ev = sim_top.LAST.get("events", 0)
    res = dict(lanes=a.lane, size=a.size, image_lanes=a.lanes, refill=a.refill, dma_log2=a.dma, hash=a.hash,
               run_s=run_s, events=ev,
               events_per_s=ev / run_s if run_s else None, pass_=rc == 0, ctrl=ctl)
    print(f"run on the board: {run_s:.6f} s between the marks (RUN set .. all drained/done), "
          f"{ev} events, {ev / run_s:.4g} events/s; PC wait {wall:.1f} s")
    if pw is not None:
        modes = pw["scan_mode"]
        res["power"] = {"period_us": a.power_period, "status": pw["status"], "sweeps_failed": pw["sweeps_failed"],
                        "idle": pwr.window(pw["recs"], modes,     # core 1 starts logging seconds after core 0
                                           max(gt[0], pw["recs"][0][0] if pw["recs"] else gt[0]), gt[1]),
                        "run": pwr.window(pw["recs"], modes, run_gt[0], run_gt[1])}
        for w in ("idle", "run"):
            d = res["power"][w]
            print(f"  {w:4s}: {d.get('records', 0)} samples, UCD total {d.get('total_w', float('nan')):.3f} W, "
                  + ", ".join(f"{n} {d[n]['w']:.3f} W" for n in pwr.RAILS.values() if n in d))
        pi, pr = res["power"]["idle"].get("total_w"), res["power"]["run"].get("total_w")
        if pi is not None and pr is not None and ev:
            res["nj_per_event_gross_ucd"] = pr / (ev / run_s) * 1e9
            res["nj_per_event_net_ucd"] = (pr - pi) / (ev / run_s) * 1e9
            print(f"  energy per event (UCD rails, PS not included): {res['nj_per_event_gross_ucd']:.3f} nJ gross, "
                  f"{res['nj_per_event_net_ucd']:.3f} nJ net of idle")
    if a.json:
        a.json.write_text(json.dumps(res, indent=1, default=str))
    return rc


if __name__ == "__main__":
    sys.exit(main())
