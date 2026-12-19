"""S3 sizing (docs/supervisor_scope.md S3; work_plan.md W6): the voxel-slot lane's C model (study/voxel_lane.c)
on the spatial harness (spatial_bench.py part C: A + B <-> C on 4^3 voxels, 1e3 and 1e5 copies, k dt = 0.05).

For each sampler setting: accuracy against the exact ensemble (rssa_cpu on the IR lattice) and against
spatial_os.c (the same splitting with a double-precision sampler: isolates the sampler's own error), and the
lane's cycles per trajectory, from which the image's rate and energy per trajectory are projected.

Writes study/results/voxel_lane_check.json. Usage: python study/voxel_lane_check.py [--spec-only]
(--spec-only: only the specified design's rows, merged into the existing file.)
"""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

if __name__ != "__main__":
    raise SystemExit

ROOT = Path(__file__).resolve().parent.parent
for d in (ROOT, ROOT / "study", ROOT / "stage0", ROOT / "compiler", ROOT / "stage1"):
    sys.path.insert(0, str(d))
import numpy as np  # noqa: E402

import bngnet  # noqa: E402
import ir as I  # noqa: E402
import lattice  # noqa: E402
import math  # noqa: E402
from ssa_model import diffuse as DF  # noqa: E402
from spatial import os_input, run_os  # noqa: E402
from ssafpga import Model, config, engines as E  # noqa: E402

CLOCK = 200e6


def rx(re, pr, c, name):
    return bngnet.Reaction(reactants=re, products=pr, c=c, k_bng=c, rate_expr=repr(c), name=name)


def vl(text, T, n, seed, dt, nb=16, mu0=40, zb=10, s=1, tab=0, cf=1, spec=None):
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write(text)
    env = config.tool_env()
    if spec:
        with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as g:
            g.write(spec)
        env = dict(env, VL_SPEC=g.name)
    try:
        r = subprocess.run([str(ROOT / "study" / "voxel_lane.exe"), f.name, f"{T:g}", str(n), str(seed), repr(dt), str(nb),
                            f"{mu0:g}", str(zb), str(s), "64", "20", str(tab), str(cf)], capture_output=True, text=True, env=env)
    finally:
        Path(f.name).unlink()
        if spec:
            Path(g.name).unlink()
    if r.returncode:
        raise SystemExit(r.stderr)
    return json.loads(r.stdout)


def zstats(m1, v1, n1, m2, v2, n2):
    m1, v1, m2, v2 = map(np.asarray, (m1, v1, m2, v2))
    ok = (m2 > 1) & (v2 > 0.5)
    z = np.abs(m1 - m2)[ok] / np.sqrt(np.maximum(v1[ok], 0) / n1 + v2[ok] / n2)
    return dict(z_max=round(float(z.max()), 2), z_rms=round(float(np.sqrt((z ** 2).mean())), 2),
                var_err_med=round(float(np.median(np.abs(v1[ok] / v2[ok] - 1))), 4))


SPEC_ONLY = "--spec-only" in sys.argv
OUTF = ROOT / "study" / "results" / "voxel_lane_check.json"
out = [r for r in json.load(open(OUTF)) if not r.get("spec")] if SPEC_ONLY and OUTF.exists() else []
hop = {"A": 16.0, "B": 16.0, "C": 8.0}
dt = 0.05 / 16
for lev, n0, c_on, nref, n in (("1e3", 1000, 1e-3, 8000, 16000), ("1e5", 100000, 1e-5, 800, 8000)):
    net = bngnet.Network(name=f"bind{n0}", species=["A", "B", "C"], x0=[n0, n0, 0],
                         reactions=[rx({0: 1, 1: 1}, {2: 1}, c_on, "on"), rx({2: 1}, {0: 1, 1: 1}, 1.0, "off")], params={})
    p = E.Problem(Model(None, ROOT / "bind.net", lattice.on_lattice(I.from_network(net), (4, 4, 4), hop)), 1.0)
    ref = E.RssaCpu().run(p, nref, 21).mom
    os_ = run_os(net, (4, 4, 4), hop, 1.0, dt, n=n, seed=6)
    text = os_input(net, (4, 4, 4), hop)
    print(lev, "spatial_os vs exact", zstats(os_["mean"], os_["var"], n, ref.mean, ref.var, nref), flush=True)
    # the specified design (docs/voxel_lane.md): integer tables for this harness's hop rates and h = dt / 2
    nbr = DF.neighbours((4, 4, 4))
    qs = [1 - math.exp(-hop[s] * dt / 2) for s in ("A", "B", "C")]
    spec = DF.export_tables(DF.leave_tables(qs, [len(b) for b in nbr]), DF.split_tables(), 3)
    # (mu0, samplers, CDF tables for n <= 16, Cornish-Fisher term, spec): the exploration, then the design
    for mu0, s, tab, cf, sp in ((40, 1, 0, 0, 0), (10, 1, 0, 0, 0), (10, 1, 0, 1, 0), (4, 1, 0, 1, 0), (10, 1, 1, 1, 0),
                                (10, 2, 1, 1, 0), (10, 4, 1, 1, 0), (10, 8, 1, 1, 0),
                                (10, 1, 1, 0, 1), (10, 2, 1, 0, 1), (10, 4, 1, 0, 1), (10, 8, 1, 0, 1)):
        if SPEC_ONLY and not sp:
            continue
        if True:
            d = vl(text, 1.0, n, 7, dt, mu0=mu0, s=s, tab=tab, cf=cf, spec=spec if sp else None)
            row = dict(level=lev, mu0=mu0, nb=16, zb=10, samplers=s, cdf_tables=tab, cornish_fisher=cf, spec=sp, n=n,
                       vs_exact=zstats(d["mean"], d["var"], n, ref.mean, ref.var, nref),
                       vs_spatial_os=zstats(d["mean"], d["var"], n, os_["mean"], os_["var"], n),
                       **{k: d[k] for k in ("reaction_events_per_traj", "draws_per_traj", "bernoulli_draws_per_traj",
                                            "geometric_draws_per_traj", "normal_draws_per_traj", "reaction_cycles_per_traj",
                                            "diffusion_cycles_per_traj", "cycles_per_traj")})
            row["lane_ms_per_traj"] = round(1e3 * d["cycles_per_traj"] / CLOCK, 4)
            out.append(row)
            print(json.dumps(row), flush=True)
json.dump(out, open(OUTF, "w"), indent=1)
