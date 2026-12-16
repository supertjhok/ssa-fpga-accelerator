"""Time the C MFK solver on the ZC706's Cortex-A9 (core 0, 800 MHz) and on the host, for one model.

Usage: python study/mfk_arm/run_arm.py MODEL T [--image stage3/build/img_5x32x16] [--no-board]
Generates mfk_model.h, builds the host binary (gcc -O2) and the ARM app (vitis -s vitis_mfkarm.py),
loads and runs the app on core 0 through xsdb (PS only: the PL is left as it is), and reads the result
block (mfk.c). Appends a record to study/results/mfk_arm.jsonl.
The board is shared: check that no other hw_server/xsdb session is using it first.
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
ROOT = HERE.parent.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT))
from gen_model import header  # noqa: E402
from ssafpga import config  # noqa: E402

VBIN = os.environ.get("SSA_VITIS_BIN", "C:/AMDDesignTools/2026.1/Vitis/bin")
XSDB, VITIS = os.path.join(VBIN, "xsdb.bat"), os.path.join(VBIN, "vitis.bat")
ARM_WORK = Path(os.environ.get("SSA_ARM_WORK", "C:/temp/ssa_arm"))
ELF = ARM_WORK / "ws/mfkarm/build/mfkarm.elf"
RUN = ARM_WORK / "run_mfk"
RES = 0x01E00000
GT_HZ = 400e6   # A9 global timer = CPU clock / 2


def host(model: str) -> list[dict]:
    exe = HERE / "mfk_host.exe"
    r = subprocess.run(["gcc", "-O2", "-o", str(exe), str(HERE / "mfk.c"), "-lm"], capture_output=True, text=True,
                       env=config.tool_env())
    if r.returncode:
        raise SystemExit(r.stderr)
    out = subprocess.run([str(exe)], capture_output=True, text=True, env=config.tool_env()).stdout
    return [json.loads(l) for l in out.splitlines()]


def stop_vitis_servers_since(t0: float) -> None:
    """Stop Vitis servers (java ... vitis-server) created after t0 (epoch seconds): the ones our build started."""
    ps = ("$t0 = [DateTimeOffset]::FromUnixTimeSeconds(%d).LocalDateTime; "
          "Get-CimInstance Win32_Process -Filter \"Name='java.exe'\" | "
          "Where-Object { $_.CommandLine -match 'vitis-server' -and $_.CreationDate -ge $t0 } | "
          "ForEach-Object { Stop-Process -Force -Id $_.ProcessId }") % int(t0)
    subprocess.run(["powershell", "-NoProfile", "-Command", ps], capture_output=True)


def build_arm() -> None:
    """vitis -s leaves its server running (started asynchronously, it outlives dispose()), and the next
    build then finds the workspace in use: stop the servers started since this build began."""
    t0 = time.time()
    try:
        r = subprocess.run([VITIS, "-s", str(HERE / "vitis_mfkarm.py")], capture_output=True, text=True)
    finally:
        time.sleep(5)
        stop_vitis_servers_since(t0 - 1)
    if not ELF.exists() or "ELF" not in r.stdout:
        sys.stdout.write(r.stdout[-3000:] + r.stderr[-2000:])
        raise SystemExit("ARM build failed")
    print(f"ARM build {time.time() - t0:.0f} s")


def run_board(ps7_init: Path, N: int, timeout_s: float) -> list[dict]:
    RUN.mkdir(parents=True, exist_ok=True)
    out = RUN / "res.bin"
    out.unlink(missing_ok=True)
    nwords = 2 + 2 * (6 + 2 * (1 + 2 * N))
    tcl = f"""
connect
targets -set -nocase -filter {{name =~ "*A9*#1"}}
catch {{stop}}
targets -set -nocase -filter {{name =~ "*A9*#0"}}
catch {{stop}}
rst -processor
mwr -force 0xF8F027FC 0xFFFF
while {{[mrd -force -value 0xF8F027FC] != 0}} {{}}
mwr -force 0xF8F02730 0
source {ps7_init.as_posix()}
ps7_init
ps7_post_config
mwr -force {RES:#x} 0
dow {ELF.as_posix()}
con
set st 0
for {{set i 0}} {{$i < {int(timeout_s / 0.25)}}} {{incr i}} {{
    after 250
    if {{[catch {{set st [mrd -force -value {RES:#x}]}}]}} {{ continue }}
    if {{$st == 2}} break
}}
catch {{stop}}
puts "STATUS $st"
mrd -force -bin -file {out.as_posix()} {RES:#x} {nwords}
disconnect
"""
    (RUN / "run.tcl").write_text(tcl)
    p = subprocess.run([XSDB, str(RUN / "run.tcl")], capture_output=True, text=True)
    (RUN / "xsdb.log").write_text(p.stdout + p.stderr)
    if "STATUS 2" not in p.stdout:
        sys.stdout.write(p.stdout[-2000:] + p.stderr[-1000:])
        raise SystemExit("ARM run did not finish")
    b = out.read_bytes()
    w = struct.unpack(f"<{len(b) // 4}I", b)
    res, off = [], 2
    for mode in ("mfk", "lna"):
        nfev, steps, rej, ok, lo, hi = w[off:off + 6]
        d = struct.unpack(f"<{1 + 2 * N}d", b[(off + 6) * 4:(off + 6) * 4 + 8 * (1 + 2 * N)])
        res.append(dict(mode=mode, nfev=nfev, steps=steps, rejects=rej, ok=ok, arm_us=((hi << 32) | lo) / GT_HZ * 1e6,
                        events=d[0], mean=list(d[1:1 + N]), var=list(d[1 + N:])))
        off += 6 + 2 * (1 + 2 * N)
    return res


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("model"); ap.add_argument("T", type=float)
    ap.add_argument("--image", type=Path, default=ROOT / "stage3/build/img_5x32x16")
    ap.add_argument("--timeout", type=float, default=120)
    ap.add_argument("--no-board", action="store_true")
    a = ap.parse_args()
    (HERE / "mfk_model.h").write_text(header(a.model, a.T, 1e-5, 1e-6))
    h = host(a.model)
    N = h[0]["N"]
    rec = dict(model=a.model, T=a.T, N=N, M=h[0]["M"], host=[{k: r[k] for k in ("mode", "nfev", "host_us")} for r in h])
    if not a.no_board:
        build_arm()
        arm = run_board(a.image / "ssa_zc706_ps7_init.tcl", N, a.timeout)
        for x, y in zip(arm, h):
            dm = max(abs(p - q) / max(abs(q), 1e-9) for p, q in zip(x["mean"], y["mean"]))
            x["max_rel_diff_vs_host"] = dm
        rec["arm"] = [{k: r[k] for k in ("mode", "nfev", "steps", "ok", "arm_us", "events", "max_rel_diff_vs_host")} for r in arm]
    print(json.dumps(rec))
    with open(ROOT / "study/results/mfk_arm.jsonl", "a") as f:
        f.write(json.dumps(rec) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
