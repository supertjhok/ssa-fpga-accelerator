#!/usr/bin/env python3
"""Bit-exact check of the RTL lane against the C copy of the stage-1 specification.

1. gen_model.py writes the package and the RNG states of K slots (streams first .. first+K-1).
2. XSIM (xvlog / xelab / xsim from Vivado) runs the lane until every slot reaches T_end and dumps
   each slot: events, final time, statistics, final counts.
3. lane_a.exe (stage1/c, same model, same formats) runs the same K trajectories in `traj` mode.
4. Every field of every slot must be identical.

Usage: python stage2/sim.py MODEL.net T_END [--slots 64] [--count-bits 17] [--seed 1] [--first 0] [--keep]
"""
from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "stage1"))
from ssa_model.lane_a import CompiledModel, LaneConfig, export_text  # noqa: E402

VIVADO_BIN = Path(os.environ.get("SSA_VIVADO_BIN", r"C:\AMDDesignTools\2026.1\Vivado\bin"))
MINGW = os.environ.get("SSA_MINGW_BIN", r"C:\msys64\mingw64\bin")
RTL = [HERE / "rtl" / "ssa_common.sv", HERE / "rtl" / "rate_table.sv", HERE / "rtl" / "lane_a.sv"]
TB = HERE / "tb" / "tb_lane_a.sv"


def tool(name: str) -> str:
    return str(VIVADO_BIN / f"{name}.bat")


def run(cmd: list[str], cwd: Path) -> str:
    r = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    if r.returncode != 0:
        sys.stdout.write(r.stdout[-6000:] + r.stderr[-3000:])
        raise SystemExit(f"failed: {' '.join(cmd[:2])}")
    return r.stdout


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("net")
    ap.add_argument("T", type=float)
    ap.add_argument("--slots", type=int, default=64)
    ap.add_argument("--count-bits", type=int, default=17)
    ap.add_argument("--configurable", nargs="+", metavar="M_MAX N_MAX | auto", default=None)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--first", type=int, default=0)
    ap.add_argument("--build", type=Path, default=None)
    a = ap.parse_args()
    a.net = str(Path(a.net).resolve())
    name = Path(a.net).stem
    tag = ("_cfg" + "x".join(a.configurable)) if a.configurable else ""
    build = a.build or HERE / "build" / f"{name}_T{a.T:g}_s{a.seed}_f{a.first}{tag}"
    build.mkdir(parents=True, exist_ok=True)
    run([sys.executable, str(HERE / "gen_model.py"), a.net, str(a.T), str(build), "--slots", str(a.slots),
         "--seed", str(a.seed), "--first", str(a.first), "--count-bits", str(a.count_bits),
         *(["--configurable", *a.configurable] if a.configurable else [])], build)
    t0 = time.time()
    run([tool("xvlog"), "-sv", str(build / "lane_model_pkg.sv"), *map(str, RTL), str(TB)], build)
    run([tool("xelab"), "-debug", "off", "-O3", "tb_lane_a", "-s", "tb_sim"], build)
    out = run([tool("xsim"), "tb_sim", "--runall"], build)
    m = re.search(r"RESULT cycles=(\d+) events=(\d+) events_per_cycle=([\d.]+)", out)
    if not m or "TIMEOUT" in out:
        sys.stdout.write(out[-3000:])
        raise SystemExit("simulation did not finish")
    print(f"RTL: {m.group(2)} events in {m.group(1)} cycles ({float(m.group(3)):.3f} events/cycle), "
          f"simulated in {time.time() - t0:.0f} s")
    # C reference
    cfg = LaneConfig(count_bits=a.count_bits)
    model = CompiledModel.from_net_file(a.net)
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write(export_text(model, cfg, a.T))
        path = f.name
    try:
        env = dict(os.environ, PATH=MINGW + os.pathsep + os.environ.get("PATH", ""))
        ref = subprocess.run([str(ROOT / "stage1" / "c" / "lane_a.exe"), path, str(a.seed), str(a.first),
                              str(a.slots), "traj", "1"], capture_output=True, text=True, check=True, env=env).stdout
    finally:
        os.remove(path)
    want = [l.split() for l in ref.strip().splitlines()]
    got = [l.split() for l in (build / "rtl_traj.txt").read_text().strip().splitlines()]
    fields = ["index", "events", "t_final", "stalls", "trunc0", "neg", "ovf", "absorbed", "gapx"]
    bad = 0
    for w, g in zip(want, got):
        if w != g:
            bad += 1
            if bad <= 5:
                diffs = [f"{(fields + [f'x{i}' for i in range(len(w))])[k]}: C {w[k]} RTL {g[k]}"
                         for k in range(len(w)) if k >= len(g) or w[k] != g[k]]
                print(f"slot {w[0]} differs: " + "; ".join(diffs[:6]))
    if len(want) != len(got):
        print(f"slot count differs: C {len(want)}, RTL {len(got)}")
        bad += 1
    ev = sum(int(w[1]) for w in want)
    print(f"{'PASS' if not bad else 'FAIL'}: {len(want) - bad}/{len(want)} slots identical "
          f"({ev} events, every field)")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())


def netlist_adapter(build: Path, module: str, rtl: Path) -> list[Path]:
    """Gate-level runs: the synthesized `module` (build/<module>_funcsim.v, write_verilog -mode funcsim) renamed
    <module>_gl, behind a `module` with the RTL's parameters and ports (the netlist flattens array ports to
    escaped names; its parameters are fixed). Returns the files to compile (adapter: SystemVerilog)."""
    import re
    net = (build / f"{module}_funcsim.v").read_text()
    net = re.sub(rf"^module {module}\b", f"module {module}_gl", net, count=1, flags=re.M)
    (build / f"{module}_gl.v").write_text(net)
    i = net.index(f"module {module}_gl")
    ports = re.findall(r"^\s*(?:input|output)\s*(?:\[[^\]]*\])?\s*(\\\S+|\w+)\s*;", net[i:net.index("endmodule", i)], flags=re.M)
    conns = [f".{n} ({n[1:] if n.startswith(chr(92)) else n})" for n in ports]
    src = rtl.read_text()
    m = re.search(rf"^module {module}\b", src, flags=re.M)
    hdr = src[m.start():src.index("\n);", m.start()) + 3]
    (build / f"{module}_adapter.sv").write_text("`default_nettype none\n" + hdr + f"\n    {module}_gl u_gl (\n        "
                                                + ",\n        ".join(conns) + ");\nendmodule\n`default_nettype wire\n")
    return [build / f"{module}_adapter.sv", build / f"{module}_gl.v"]


def glbl() -> Path:
    """Vivado's glbl.v (gate-level runs need it as a second top)."""
    return Path(tool("xvlog")).parents[1] / "data" / "verilog" / "src" / "glbl.v"
