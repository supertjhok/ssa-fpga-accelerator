#!/usr/bin/env python3
"""Count and propensity ranges of the benchmark models, under the Design A formats.

Runs the C lane at the default (recommended) formats and reports, over all trajectories and events:
  max_count        largest species count reached -> bits needed for counts
  max_gap_binades  largest gap between the biggest and the smallest nonzero propensity in one event
                   (binary orders of magnitude). Propensities more than W binades below the biggest
                   truncate to zero; the run also counts those directly (truncated_to_zero).
  overflow         count updates beyond the count width (24 bits)

Usage: python stage1/ranges.py [--threads 20]
Writes stage1/results/ranges.json.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from ssa_model.lane_a import CompiledModel, LaneConfig, export_text  # noqa: E402

ROOT = HERE.parent
EXE = HERE / "c" / "lane_a.exe"
MINGW = os.environ.get("SSA_MINGW_BIN", r"C:\msys64\mingw64\bin")
CASES = [  # model file, T, trajectories (same T as the stage-0 baselines)
    (ROOT / "third_party/catalyst_models/multistate.net", 50.0, 2000),
    (ROOT / "stage0/models/vilar_oscillator.net", 1000.0, 1000),
    (ROOT / "third_party/catalyst_models/multisite2.net", 10.0, 200),
    (ROOT / "third_party/catalyst_models/egfr_net.net", 10.0, 20),
]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--threads", type=int, default=20)
    a = ap.parse_args()
    cfg = LaneConfig()
    out = {}
    for net, T, K in CASES:
        m = CompiledModel.from_net_file(net)
        with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
            f.write(export_text(m, cfg, T))
            path = f.name
        try:
            env = dict(os.environ, PATH=MINGW + os.pathsep + os.environ.get("PATH", ""))
            r = json.loads(subprocess.run([str(EXE), path, "1", "0", str(K), "moments", str(a.threads)],
                                          capture_output=True, text=True, check=True, env=env).stdout.splitlines()[-1])
        finally:
            os.remove(path)
        keep = {k: r[k] for k in ("trajectories", "events", "events_per_s", "max_count", "max_gap_binades",
                                  "truncated_to_zero", "overflow", "negative", "stalls", "gap_exceeded")}
        keep["count_bits_needed"] = int(r["max_count"]).bit_length()
        keep["T"] = T
        out[net.stem] = keep
        print(f"{net.stem:18s} T={T:<6g} K={K:<5d} events {r['events']:.3g}  max count {r['max_count']} "
              f"({keep['count_bits_needed']} bits)  max gap {r['max_gap_binades']} binades  "
              f"trunc0 {r['truncated_to_zero']}  overflow {r['overflow']}  stalls {r['stalls']}  "
              f"({r['sim_wall_s']:.0f} s, {r['events_per_s']:.3g} events/s)", flush=True)
    (HERE / "results" / "ranges.json").write_text(json.dumps(out, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
