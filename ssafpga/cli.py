"""ssafpga: command-line interface. `ssafpga COMMAND --help` for each command."""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

from . import config, hw, image_inventory, partition
from .model import Model
from .simulate import build_c, simulate, trajectories


def _load(a) -> Model:
    opts = {}
    if getattr(a, "convention", None):
        opts["convention"] = a.convention
    if getattr(a, "substance_units", None):
        opts["substance_units"] = a.substance_units
    return Model.load(a.model, **opts)


def cmd_info(a) -> int:
    m = _load(a)
    if a.json:
        print(json.dumps({**m.info(), "reactions_list": [str(r) for r in m.reactions] if m.plain else None},
                         indent=1))
        return 0
    i = m.info()
    print(f"{m.name}: {i['species']} species, {i['reactions']} reactions (max order {i['max_order']})")
    if i["lane_size"]:
        M, N = i["lane_size"]
        print(f"lane size {M}x{N}: board image {i['image']} ({i['lanes_per_image']} lanes)")
    elif i["board_family"]:
        print(f"Board geometry candidate {i['board_family']} (use supervise for eligibility)")
    else:
        print("Use supervise to check engine support for these features")
    print("Features  " + ", ".join(i["features"]))
    for reason in i["unsupported"]:
        print("Unsupported  " + reason)
    counts = list(m.x0.items())
    limit = len(counts) if a.all else 20
    print("initial counts: " + ", ".join(f"{s}={v}" for s, v in counts[:limit])
          + (f" ... {len(counts)-limit} more" if len(counts) > limit else ""))
    if not m.plain:
        return 0
    rs = m.reactions
    show = rs if a.all or len(rs) <= 40 else rs[:20]
    print("reactions:")
    for j, r in enumerate(show):
        print(f"  {j:3d}  {r}")
    if len(show) < len(rs):
        print(f"  ... {len(rs) - len(show)} more (--all lists every one)")
    return 0


def cmd_simulate(a) -> int:
    m = _load(a)
    if a.traj:
        tr = trajectories(m, a.T, a.n, a.seed, a.first, a.threads)
        out = open(a.traj, "w", newline="") if a.traj != "-" else sys.stdout
        w = csv.writer(out)
        w.writerow(["stream", "events", "t_last", "absorbed", *m.species])
        for t in tr:
            w.writerow([t.index, t.events, f"{t.t_last:.9g}", int(t.absorbed), *t.counts.values()])
        if out is not sys.stdout:
            out.close()
            print(f"{len(tr)} trajectories -> {a.traj}")
        return 0
    e = simulate(m, a.T, a.n, a.seed, a.first, a.threads)
    if a.json:
        print(json.dumps(e.__dict__, indent=1))
        return 0
    print(f"{m.name}, T = {a.T:g}: {e.trajectories} trajectories, {e.events} events, "
          f"{e.wall_s:.2f} s ({e.events / max(e.wall_s, 1e-9):.3g} events/s)")
    print(e.table())
    bad = {k: v for k, v in e.flags.items() if v}
    if bad:
        print("flags: " + ", ".join(f"{k}={v}" for k, v in bad.items()))
    return 0


def cmd_export(a) -> int:
    out = _load(a).to_sbml(a.out, a.style, a.volume)
    print(f"wrote {out} ({a.style} style)")
    return 0


def cmd_build_c(a) -> int:
    print(f"built {build_c(verbose=True, lane_b=a.lane_b)}")
    return 0


def cmd_config(a) -> int:
    print(f"repository: {config.ROOT}")
    for name, path, ok, what in config.summary():
        print(f"  {name:<15} {'ok     ' if ok else 'MISSING'} {path}   ({what})")
    return 0


def cmd_check(a) -> int:
    size = None if a.size is None else ("auto" if a.size == ["auto"] else tuple(int(v) for v in a.size))
    r = hw.check_rtl(a.model, a.T, a.slots, a.seed, a.first, size, echo=True)
    return 0 if r else 1


def cmd_check_top(a) -> int:
    r = hw.check_top(a.lane, tuple(a.size), a.lanes, a.refill, a.dma, echo=True)
    return 0 if r else 1


def cmd_board(a) -> int:
    r = hw.run_board(a.lane, tuple(a.size), a.lanes, a.image, a.program, a.refill, a.dma, a.hash,
                     a.power, a.pl_reset, a.timeout, a.json, echo=True)
    return 0 if r else 1


def cmd_partition(a) -> int:
    p = partition(_load(a), a.T, a.capacity, slots=a.slots, cache=not a.no_cache)
    if a.json:
        print(json.dumps(p, indent=2, allow_nan=False))
    else:
        noun = "block" if p["blocks"] == 1 else "blocks"
        print(f"Preferred DDR image {p['image']}, {p['bounds']} bounds")
        print(f"{p['blocks']} {noun}, layout {p['chosen']}, pilot {p['pilot']['mode']}")
        print(f"Model cache {p['cache']}  residency source {p['decision']['source']}")
        print("Resident blocks  " + ", ".join(map(str, p["pins"])))
        weights = p["residency"]["weights"]
        if p["pilot"]["mode"] == "diag" and sum(weights):
            print(f"Predicted firing share  {sum(weights[i] for i in p['pins']) / sum(weights):.2%}")
        elif "reason" in p["pilot"]:
            print("Topology fallback  " + p["pilot"]["reason"])
    return 0


def cmd_images(a) -> int:
    rows = image_inventory()
    if a.json:
        print(json.dumps(rows, indent=2))
    else:
        for row in rows:
            print(row["image_id"], row["status"].ljust(8), row["name"], row.get("error", ""))
    return int(any(row["status"] == "invalid" for row in rows))


def cmd_fit(a) -> int:
    from .forward import ForwardModel
    with Path(a.measurements).open(encoding="utf-8-sig", newline="") as f:
        rows = csv.reader(f)
        header = next(rows, [])
        if len(header) < 2 or header[0] != "time":
            raise ValueError("measurement CSV needs time followed by output names")
        data = [list(map(float, row)) for row in rows]
    if not data or any(len(row) != len(header) for row in data):
        raise ValueError("provide complete observation rows")
    sim = ForwardModel(_load(a), a.parameters, [r[0] for r in data], header[1:],
                       n=a.n, seed=a.seed, threads=a.threads)
    fit = sim.fit([r[1:] for r in data], sigma=a.sigma, bounds=a.bounds, maxiter=a.maxiter)
    print(json.dumps(dict(success=bool(fit.success), message=str(fit.message), engine=sim.engine,
                          n=a.n, seed=a.seed, evaluations=int(fit.nfev), objective=float(fit.fun),
                          parameters=dict(zip(sim.parameters, fit.x.tolist()))), indent=2))
    return 0 if fit.success else 1


def cmd_export_omex(a) -> int:
    from .exchange import export_omex
    print(export_omex(_load(a), a.archive, T=a.T, steps=a.steps))
    return 0


def cmd_run_omex(a) -> int:
    from .exchange import load_omex
    from .supervise import Preferences
    if a.n < 1:
        raise ValueError("specify a positive trajectory count")
    prefs = Preferences(n=a.n, devices=("cpu",), threads=a.threads, metering=a.metering)
    return _report(load_omex(a.archive).run(prefs, seed=a.seed), a)


def _report(r, a):
    if not getattr(a, "plan_only", False):
        print(r.report(top=a.top))
    if a.json:
        Path(a.json).write_text(json.dumps(r.to_json(), indent=1, default=float))
        print(f"results -> {a.json}")
    for path in (a.csv, a.hdf5):
        if path:
            print(f"results -> {r.save(path)}")
    return 0


def cmd_supervise(a) -> int:
    from . import supervise as S
    devices = tuple(d for d in (a.devices or ("cpu", "gpu", "board")) if not getattr(a, f"no_{d}"))
    if not devices or len(set(devices)) != len(devices):
        raise ValueError("select at least one device and list each device once")
    if a.top <= 0 or a.pilot_s <= 0:
        raise ValueError("--top and --pilot-s must be positive")
    if a.plan_only and (a.csv or a.hdf5):
        raise ValueError("CSV and HDF5 require a completed ensemble")
    stopping = None
    if a.stop_atol is not None:
        stopping = S.StopRule(a.stop_atol, a.stop_batch, a.confidence, a.stop_bounds)
    elif a.stop_bounds or a.stop_batch != 256 or a.confidence != .95:
        raise ValueError("stopping options require --stop-atol")
    prefs = S.Preferences(accuracy=a.accuracy, weight=a.weight, order=a.order, n=a.n, precision=a.precision,
                          stopping=stopping, mfk_ssa=a.mfk_ssa, mfk_device=a.mfk_device,
                          board_image=a.board_image, board_runs=a.board_runs,
                          persistent_cuda=not a.no_persistent_cuda,
                          deadline_s=a.deadline, deadline_p=a.deadline_p, energy_j=a.energy, energy_basis=a.energy_basis, metering=a.metering,
                          board_meter=a.board_meter,
                          devices=devices, threads=a.threads or 20, fallback_exact=not a.no_fallback,
                          pilot_s=a.pilot_s, outputs=tuple(a.outputs) if a.outputs else None,
                          check_stages=a.check_stages, check_power=a.check_power)
    r = S.run(_load(a), a.T, prefs, seed=a.seed, plan_only=a.plan_only, force=a.force, times=a.times)
    return _report(r, a)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="ssafpga", description="Simulate reaction networks on CPU, CUDA GPU "
                                 "and Zynq FPGA. Use supervise to choose engines and run ensembles.")
    sub = ap.add_subparsers(dest="cmd", required=True, metavar="COMMAND")

    def model_args(p):
        p.add_argument("model", help="BioNetGen .net or SBML (.xml, .sbml) file")
        p.add_argument("--convention", choices=("default", "literal", "copasi"),
                       help="SBML: how a kinetic law maps to a propensity (compiler/README.md)")
        p.add_argument("--substance-units", choices=("declared", "item", "mole"),
                       help="SBML: substance unit of the amounts")

    p = sub.add_parser("info", help="model features, initial counts and candidate board geometry")
    model_args(p)
    p.add_argument("--all", action="store_true", help="list every initial count and plain reaction")
    p.add_argument("--json", action="store_true")
    p.set_defaults(fn=cmd_info)

    p = sub.add_parser("images", help="verify saved board bundles offline")
    p.add_argument("--json", action="store_true")
    p.set_defaults(fn=cmd_images)

    p = sub.add_parser("partition", help="plan DDR reaction blocks and MFK residency offline")
    model_args(p)
    p.add_argument("T", type=float, help="end time")
    p.add_argument("--capacity", type=int, default=4096, help="reactions per block (1..4096)")
    p.add_argument("--slots", type=int, default=16, help="concurrent streams for residency planning (1..16)")
    p.add_argument("--no-cache", action="store_true", help="compute a fresh plan without reading or writing cache files")
    p.add_argument("--json", action="store_true", help="include reaction order, weights and block sizes")
    p.set_defaults(fn=cmd_partition)

    p = sub.add_parser("simulate", help="ensemble with the bit-exact C lane: moments at T, or end states")
    model_args(p)
    p.add_argument("T", type=float, help="end time")
    p.add_argument("-n", type=int, default=10000, help="trajectories (default 10000)")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--first", type=int, default=0, help="first RNG stream (trajectory i uses first + i)")
    p.add_argument("--threads", type=int, help="OpenMP threads (default: all)")
    p.add_argument("--traj", metavar="CSV", help="write every trajectory's end state to CSV ('-': stdout)")
    p.add_argument("--json", action="store_true")
    p.set_defaults(fn=cmd_simulate)

    p = sub.add_parser("export", help="write a model as SBML Level 3")
    model_args(p)
    p.add_argument("out")
    p.add_argument("--style", choices=("stochastic", "deterministic"), default="stochastic")
    p.add_argument("--volume", type=float, default=1e-15, help="litres, deterministic style")
    p.set_defaults(fn=cmd_export)

    p = sub.add_parser("build-c", help="compile the C copy of the lane (gcc -O2 -fopenmp)")
    p.add_argument("--lane-b", action="store_true", help="build the Design B shared-bound model")
    p.set_defaults(fn=cmd_build_c)

    p = sub.add_parser("config", help="tool paths in effect (SSA_* environment variables)")
    p.set_defaults(fn=cmd_config)

    p = sub.add_parser("check", help="one RTL lane in xsim vs the C copy, every field of every slot")
    p.add_argument("model")
    p.add_argument("T", type=float)
    p.add_argument("--slots", type=int, default=64)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--first", type=int, default=0)
    p.add_argument("--size", nargs="+", metavar="M N | auto",
                   help="build the configurable lane of a board image instead of a per-model lane")
    p.set_defaults(fn=cmd_check)

    lane_help = "MODEL:T[:SEED[:FIRST]], one per lane (seed 1, first stream 64 x lane by default)"
    p = sub.add_parser("check-top", help="the multi-lane top in xsim through its register bus")
    p.add_argument("--size", nargs=2, type=int, required=True, metavar=("M", "N"))
    p.add_argument("lane", nargs="+", help=lane_help)
    p.add_argument("--lanes", type=int, help="lanes in the top (default: one per spec)")
    p.add_argument("--refill", type=int, default=0, metavar="N", help="trajectories per lane after the 64 loaded")
    p.add_argument("--dma", type=int, metavar="LOG2", help="records through the record DMA into a 2^LOG2-byte ring")
    p.set_defaults(fn=cmd_check_top)

    p = sub.add_parser("board", help="run on the ZC706 and check against the C copy")
    p.add_argument("--size", nargs=2, type=int, required=True, metavar=("M", "N"))
    p.add_argument("--lanes", type=int, required=True, help="lanes in the image (10, 7 or 5)")
    p.add_argument("lane", nargs="+", help=lane_help)
    p.add_argument("--image", help="image directory (default stage3/build/img_<L>x<M>x<N>)")
    p.add_argument("--program", action="store_true", help="reset the Zynq and load the image's bitstream first")
    p.add_argument("--pl-reset", action="store_true")
    p.add_argument("--refill", type=int, default=0, metavar="N")
    p.add_argument("--dma", type=int, metavar="LOG2", help="drain records by DMA into a 2^LOG2-byte ring (7..24)")
    p.add_argument("--hash", action="store_true", help="with --dma: keep record hashes only")
    p.add_argument("--power", type=float, metavar="IDLE_S", help="log power; IDLE_S s idle baseline first (>= 8)")
    p.add_argument("--timeout", type=float)
    p.add_argument("--json", metavar="FILE", help="write the run's results as JSON")
    p.set_defaults(fn=cmd_board)

    def result_args(p):
        p.add_argument("--json", metavar="FILE", help="write the full result (plan, moments, errors, provenance)")
        p.add_argument("--csv", metavar="FILE.csv", help="write a portable supervisor result")
        p.add_argument("--hdf5", metavar="FILE.h5", help="write a portable supervisor result (requires h5py)")

    p = sub.add_parser("fit", help="fit .net rates to a CSV of measured ensemble means")
    model_args(p)
    p.add_argument("measurements", help="CSV with time then one column per species or group")
    p.add_argument("--parameters", nargs="+", required=True, help="names of .net rate parameters")
    p.add_argument("--sigma", type=float, default=1., help="common measurement standard error")
    p.add_argument("--bounds", type=float, nargs=2, default=(0., float("inf")), metavar=("LOW", "HIGH"))
    p.add_argument("--maxiter", type=int, default=100)
    p.add_argument("-n", type=int, default=1024)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--threads", type=int, default=1)
    p.set_defaults(fn=cmd_fit)

    p = sub.add_parser("export-omex", help="archive a uniform SSA time course in SBML and SED-ML")
    model_args(p)
    p.add_argument("T", type=float)
    p.add_argument("archive")
    p.add_argument("--steps", type=int, default=10)
    p.set_defaults(fn=cmd_export_omex)

    p = sub.add_parser("run-omex", help="execute an exported SSA experiment on the CPU")
    p.add_argument("archive")
    p.add_argument("-n", type=int, required=True)
    p.add_argument("--threads", type=int, default=20)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--metering", choices=("cached", "fresh", "off"), default="cached")
    result_args(p)
    p.set_defaults(fn=cmd_run_omex, top=20)

    p = sub.add_parser("supervise", help="plan and run an ensemble across the board, GPU and CPU for your "
                                         "accuracy and speed/energy preferences (docs/supervisor_scope.md)")
    model_args(p)
    p.add_argument("T", type=float, help="end time")
    p.add_argument("--accuracy", type=float, default=0.0,
                   help="tolerated bias per moment (mean in SDs, variance relative, skewness and excess "
                        "kurtosis absolute); 0 = exact methods only (default)")
    p.add_argument("--weight", type=float, default=0.5, help="0 = fastest .. 1 = least energy (default 0.5)")
    p.add_argument("--order", type=int, default=4, help="moments 1..ORDER (default 4)")
    p.add_argument("-n", type=int, help="trajectories (default: from --precision, else 10000)")
    p.add_argument("--precision", type=float, help="target standard error, in the units of --accuracy")
    p.add_argument("--mfk-ssa", action="store_true", help="adaptive MFK–SSA with exact validation")
    p.add_argument("--mfk-device", choices=("cpu", "gpu", "gpu-auto"), default="cpu",
                   help="production for --mfk-ssa (gpu-auto compares checked and exact CUDA)")
    p.add_argument("--board-image", choices=("auto", "loaded", "direct", "array", "ddr"), default="auto",
                   help="image policy for v19 exact 10G batches")
    p.add_argument("--board-runs", type=int, default=1,
                   help="expected calls sharing an image (also enables DDR refinement in a reusable Session)")
    p.add_argument("--no-persistent-cuda", action="store_true", help="use a separate double CUDA process for each v19 batch")
    p.add_argument("--stop-atol", type=float, help="stop at simultaneous absolute precision for bounded means, -n sets cap")
    p.add_argument("--stop-batch", type=int, default=256, help="first look size, doubled until cap")
    p.add_argument("--confidence", type=float, default=.95, help="joint mean coverage for --stop-atol")
    p.add_argument("--stop-bounds", type=float, nargs=2, metavar=("LOW", "HIGH"), help="known trajectory support")
    p.add_argument("--deadline", type=float, metavar="S", help="hard limit on the run time")
    p.add_argument("--deadline-p", type=float, metavar="P",
                   help="accept only plans that can promise --deadline with this probability, e.g. 0.99")
    p.add_argument("--energy", type=float, metavar="J", help="hard limit on the energy")
    p.add_argument("--board-meter", metavar="PORT", help="measure board DC input on GPP-3323 CH1 (auto or USB port)")
    p.add_argument("--metering", choices=("cached", "fresh", "off"), default="cached",
                   help="host energy metering, with a 60 s idle baseline cache by default")
    p.add_argument("--energy-basis", choices=("marginal", "gross"), default="marginal")
    p.add_argument("--devices", nargs="+", choices=("cpu", "gpu", "board"), help="restrict eligible devices")
    p.add_argument("--times", nargs="+", type=float, help="output times ending at T")
    p.add_argument("--outputs", nargs="+", help="species or observables to report and validate")
    p.add_argument("--pilot-s", type=float, default=3., help="pilot time budget in seconds")
    p.add_argument("--check-stages", type=int, choices=(1, 2), default=1, help="planned validation looks")
    p.add_argument("--check-power", type=float, help="target pass probability at zero bias (0 to 1 exclusive)")
    for d in ("cpu", "gpu", "board"):
        p.add_argument(f"--no-{d}", action="store_true", help=f"do not use the {d}")
    p.add_argument("--no-fallback", action="store_true", help="keep approximate results whose bias check fails")
    p.add_argument("--plan-only", action="store_true", help="allow pilots and planning, skip production")
    p.add_argument("--force", default=None, metavar="PLAN",
                   help="run this plan (its label, e.g. 'rssa_cpu + dm_gpu') instead of the best one")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--threads", type=int)
    p.add_argument("--top", type=int, default=20, help="species shown (default 20)")
    result_args(p)
    p.set_defaults(fn=cmd_supervise)

    a = ap.parse_args(argv)
    try:
        return a.fn(a)
    except (OSError, ValueError, RuntimeError, OverflowError) as e:
        print(f"ssafpga: error: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
