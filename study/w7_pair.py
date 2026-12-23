"""Run matched resident W7 v19–v26 board measurements or audit saved trials."""
import argparse
import json
import math
import os
from datetime import datetime
from pathlib import Path
from statistics import median
import subprocess
import sys
import tempfile
from time import perf_counter, sleep

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from study.w7_prefetch import CASES, MODELS
from study.w7_wide_compare import match, read, stats

SERIES = {"pair": (19, 20), "quad": (20, 21), "burst": (21, 22), "ii2": (22, 23), "window": (23, 24), "compact": (24, 25), "guard": (25, 26)}
FLAGS = {19: "--prefetch", 20: "--pair", 21: "--quad", 22: "--burst", 23: "--ii2", 24: "--window", 25: "--compact", 26: "--guard"}


def release(version):
    from ssafpga import images
    return next(k for k in images.PREFETCH_IMAGES if images.W7_SERVERS[k] == version)


TIMINGS = {k: CASES[k].replace("--repeat-mfk", "") for k in
           ("bcr", "one", "none", "four", "five", "decay60", "stride60", "repair60",
            "supervisor", "session", "supervisor60", "session60")}
TIMINGS["odd"] = f"--model {MODELS}/decay60.net --T .02 --capacity 4095 --pin-count 0 --repeats 6"

# Jobs per window are fixed across releases. Include two all-resident controls.
ENERGY = {
    # name: model, horizon, pins, jobs
    "bcr": ("BCR", .1, 4, 40),
    "one": ("BCR", .1, 1, 30),
    "none": ("BCR", .1, 0, 10),
    "four": ("five", .5, 4, 36),
    "decay60": ("decay60", .02, 5, 64),
    "stride60": ("stride60", .04, 5, 100),
    "repair60": ("repair60", .02, 5, 240),
}


def coupled_egfr(path):
    """Five communicating compartments for memory stress, without model-specific RTL."""
    from ssafpga import Model
    from study.run_netstat import resolve
    net = Model.load(resolve("egfr_net")).network
    n = len(net.x0)
    def side(pop, offset):
        return ",".join(str(offset+1+j) for j, count in pop.items() for _ in range(count)) or "0"
    with path.open("w", encoding="ascii") as f:
        print("begin species", file=f)
        for cell in range(5):
            for j, count in enumerate(net.x0):
                i = cell*n+j+1
                print(i, f"S{i}", count, file=f)
        print("end species\nbegin reactions", file=f)
        k = 0
        for cell in range(5):
            for r in net.reactions:
                k += 1
                print(k, side(r.reactants, cell*n), side(r.products, cell*n), repr(r.k_bng), file=f)
        for j in range(1, 4*n+1):
            for a, b in ((j, j+n), (j+n, j)):
                k += 1
                print(k, a, b, "0.02", file=f)
        print("end reactions", file=f)


def timing_cases(series):
    cases = TIMINGS.copy()
    if series in ("burst", "ii2", "window", "compact", "guard"):
        cases["egfr5"] = f"--model {MODELS}/egfr5.net --T .1 --fixed --repeats 8"
    if series in ("ii2", "window", "compact", "guard"):
        cases["repair"] = CASES["repair"]
    if series in ("compact", "guard"):
        cases["escape60"] = f"--model {MODELS}/escape60.net --T .04 --fixed --repeats 6"
    if series == "guard":
        cases["short8"] = f"--model {MODELS}/short8.net --T .5 --capacity 64 --pin-count 0 --repeats 8"
    return cases


def energy_cases(series):
    cases = ENERGY.copy()
    if series in ("burst", "ii2", "window", "compact", "guard"):
        cases["egfr5"] = ("egfr5", .1, 5, 30)
    if series in ("ii2", "window", "compact", "guard"):
        cases["repair"] = ("repair", .1, 5, 180)
    if series in ("compact", "guard"):
        cases["escape60"] = ("escape60", .04, 5, 100)
    if series == "guard":
        cases["short8"] = ("short8", .5, 0, 30)
    return cases


def timings(folder, version, series="pair"):
    flag = FLAGS[version]
    for name, options in timing_cases(series).items():
        target = folder/f"w7_{series}_{version}_{name}.json"
        print(target.name, flush=True)
        subprocess.run([sys.executable, "-u", "stage3/bench_w7_ddr.py", flag,
                        *options.split(), "--output", str(target)], cwd=ROOT, check=True)


def window(meter, start, end, events):
    values = meter.measure(start, end, events)
    if values["board_coarse"]:
        raise RuntimeError("insufficient GPP coverage")
    # Retain bracket samples so integration can be audited independently.
    rows = meter.samples.copy()
    lo = max(i for i, r in enumerate(rows) if r.t <= start)
    hi = next(i for i, r in enumerate(rows) if r.t >= end)
    values["trace_s_V_A_W"] = [[round(r.t-start, 9), r.volts, r.amps, r.watts] for r in rows[lo:hi+1]]
    return values


def staged(link, variant, port, series="pair", *, mark=None):
    from ssafpga import Model, ddr, gpp
    from stage3.run_w7_ddr import validate
    from study.run_netstat import resolve

    report = {}
    with gpp.GPP3323(port) as meter:
        def idle():
            sleep(1)
            before = mark() if mark else None
            start = perf_counter()
            sleep(5)
            end = perf_counter()
            after = mark() if mark else None
            row = window(meter, start, end, 0)
            if mark:
                row["ticks"] = [before, after]
            return row
        report["idle"] = idle()
        print("Idle", report["idle"]["board_W"], "W", flush=True)
        for name, (model, horizon, count, jobs) in energy_cases(series).items():
            path = resolve(model) if model == "BCR" else ROOT/MODELS/f"{model}.net"
            program = ddr.compile_model(Model.load(path), horizon, 64 if name == "short8" else 4096, variant)
            if name == "short8" and program.sizes != [64]*128:
                raise ValueError("expected 128 single-group blocks")
            pins = program.pins[:count]
            oracle = program.lane.run(16, 73, deferred=True)
            ddr.upload(link, program)
            trials = []
            for _ in range(3):
                # Warm the tables and give the meter time to respond.
                until = perf_counter()+1.
                while perf_counter() < until:
                    r, x = ddr.run(link, program, 73, 16, pins)
                    validate(r, x, oracle, program.sizes)
                before = mark() if mark else None
                start = perf_counter()
                results = [ddr.run(link, program, 73, 16, pins) for _ in range(jobs)]
                end = perf_counter()
                after = mark() if mark else None
                events = sum(row["events"] for row, _ in results)
                trial = window(meter, start, end, events)
                if mark:
                    trial["ticks"] = [before, after]
                for row, final in results:
                    validate(row, final, oracle, program.sizes)
                totals = {k: sum(r[k] for r, _ in results)
                          for k in ("checked", "misses", "recalibrated", "run_s")}
                trial.update(events_s=events/(end-start), fpga_s=totals["run_s"],
                             cold_cycles=sum(r["scheduler_cycles"]["cold"] for r, _ in results),
                             checked=totals["checked"], misses=totals["misses"],
                             retries=sum(r["udp"]["retries"] for r, _ in results),
                             recalibrations=totals["recalibrated"],
                             thermal_replays=sum(bool(r.get("thermal_replay")) for r, _ in results),
                             first_c=results[0][0]["thermal_before"]["die_c"],
                             last_c=results[-1][0]["thermal_after"]["die_c"])
                if series in ("ii2", "window", "compact", "guard"):
                    trial["updates"] = sum(r["updates"] for r, _ in results)
                    trial["service_cycles"] = sum(r["scheduler_cycles"]["service"] for r, _ in results)
                    if "repair_cycles" in results[0][0]:
                        trial["repair_cycles"] = {
                            k: sum(r["repair_cycles"][k] for r, _ in results) for k in results[0][0]["repair_cycles"]}
                trials.append(trial)
                print(name, jobs, "jobs", round(events/(end-start)/1e6, 3), "M/s",
                      round(trial["board_J_per_event"]*1e9, 2), "nJ/event", flush=True)
            report[name] = dict(model=model, T=horizon, seed=73, slots=16, pins=pins, jobs=jobs,
                                ticket=program.ticket, trials=trials)
        if mark or series in ("window", "compact", "guard"):
            report["idle_after"] = idle()
    return report


def public(variant, port):
    """Time a complete metered supervisor session including JSON serialization."""
    import numpy as np
    from ssafpga import Model, Preferences, Session, ddr, gpp, images, run
    from stage3.bench_w7_ddr import moments
    path = ROOT/MODELS/"decay60.net"
    prefs = Preferences(devices=("board",), n=1024, order=2, threads=2, metering="off", board_meter=port)
    trials = []
    job = None
    for i in range(4):
        start = perf_counter()
        if job is None:
            job = Session(path, .02, prefs)
        result = job.run(seed=73)
        json.dumps(result.to_json(), allow_nan=False, default=float)
        elapsed = perf_counter()-start
        chunks = [c["w7"] for c in result.chunks]
        if any(c["image_id"] != images.RELEASES[variant] or c["programmed"] for c in chunks):
            raise RuntimeError("supervisor switched releases")
        if not i:
            program = ddr.compile_model(Model.load(path), .02, variant=variant)
            refs = [program.lane.run(16, 73, first=k, deferred=True) for k in range(0, prefs.n, 16)]
            ref = moments(np.concatenate([r["final"] for r in refs]))
        e = result.energy
        if (e["board_coarse"] or e["board_events"] != sum(r["events"] for r in refs)
                or result.n != prefs.n or e["board_window_s"] != result.wall_s):
            raise RuntimeError("supervisor count or energy mismatch")
        delta = {}
        for k in ("mean", "var"):
            values = result.at()["stats"][k]
            np.testing.assert_allclose(values, ref[k], atol=1e-7, rtol=1e-11)
            delta[k] = float(np.max(np.abs(values-ref[k])))
        trials.append(dict(end_to_end_s=elapsed, max_error=delta, production_s=result.wall_s,
                           misses=sum(c["misses"] for c in chunks), upload_s=sum(c["upload_s"] for c in chunks),
                           pins=[p for c in chunks for p in c["pin_history"]], **e))
        print("Session", i, elapsed, "s", e["board_events"], "events", e["board_samples"], "samples", flush=True)
    # Reopen the input on every call. A single external sampler brackets
    # the entire public API path, without timing its own connection setup.
    files = []
    prefs.board_meter = None
    with gpp.GPP3323(port) as meter:
        for _ in range(3):
            start = perf_counter()
            result = run(Model.load(path), .02, prefs, seed=73, verbose=False)
            json.dumps(result.to_json(), allow_nan=False, default=float)
            end = perf_counter()
            chunks = [c["w7"] for c in result.chunks]
            events = sum(int(c["work"]) for c in result.chunks)
            if (events != trials[0]["board_events"] or result.n != prefs.n or
                    any(c["image_id"] != images.RELEASES[variant] or c["programmed"] for c in chunks)):
                raise RuntimeError("file-to-JSON work mismatch")
            power = window(meter, start, end, events)
            for k in ("mean", "var"):
                np.testing.assert_allclose(result.at()["stats"][k], ref[k], atol=1e-7, rtol=1e-11)
            files.append(dict(end_to_end_s=end-start, production_s=result.wall_s,
                              misses=sum(c["misses"] for c in chunks),
                              pins=[p for c in chunks for p in c["pin_history"]], **power))
            print("File to JSON", end-start, "s", power["board_J_per_event"]*1e9, "nJ", flush=True)
    settings = dict(model=path.stem, T=.02, n=prefs.n, seed=73)
    return dict(session=dict(**settings, trials=trials), files=dict(**settings, trials=files))


def energy(folder, version, port, series="pair"):
    from ssafpga import ddr, images, net, supervise, w7
    variant = release(version)
    images.verify(images.store()/variant)
    target = folder/f"w7_{series}_{version}_energy.json"
    # Restrict only the benchmark process to the requested release.
    w7.DDR_IMAGES = (variant,)
    link = net.Link()
    try:
        ddr.require_idle(link, variant)
        report = dict(image=variant, server=version, transport="10G UDP", board=link.info(),
                      hashes=json.loads((images.store()/variant/"manifest.json").read_text())["sha256"])
        report.update(started=datetime.now().astimezone().isoformat(),
                      local_ip=link.sock.getsockname()[0], board_ip=link.addr[0])
        for key in ("staged", "session"):
            with tempfile.TemporaryDirectory() as tmp:
                supervise.LOG = Path(tmp)/"rates.jsonl"
                os.environ["SSA_MODEL_CACHE"] = tmp
                if key == "session":
                    report.update(public(variant, port))
                else:
                    report[key] = staged(link, variant, port, series)
            ddr.require_idle(link, variant)
            # Keep firmware and model in published data. Drop USB serial numbers.
            for section in ("staged", "session", "files"):
                if section not in report:
                    continue
                cases = report[section].values() if section == "staged" else [report[section]]
                for case in cases:
                    for trial in case.get("trials", [case]):
                        trial["board_meter"] = ",".join(field for field in trial["board_meter"].split(",")
                                                        if not field.startswith("SN:"))
            target.write_text(json.dumps(report, allow_nan=False)+"\n")
    finally:
        link.close()


def audit_window(row, *, session=False):
    """Check energy units and timed boundaries, including idle and short windows."""
    from ssafpga import gpp

    events, duration = row["board_events"], row["board_window_s"]
    if (row["board_coarse"] or not math.isfinite(duration) or duration <= 0 or
            not math.isclose(row["board_W"] * duration, row["board_gross_J"]) or
            (events and not math.isclose(row["board_J_per_event"] * events, row["board_gross_J"]))):
        raise ValueError("bad measurement window")
    if session:
        if row["production_s"] != duration or row["end_to_end_s"] < duration:
            raise ValueError("bad session window")
        return
    if "end_to_end_s" in row and duration != row["end_to_end_s"]:
        raise ValueError("incomplete file-to-JSON window")
    trace = [gpp.Reading(*point) for point in row["trace_s_V_A_W"]]
    check = gpp.integrate(trace, 0., duration, events)
    if (not math.isclose(check["board_gross_J"], row["board_gross_J"], abs_tol=1.e-6)
            or check["board_samples"] != row["board_samples"] or check["board_coarse"]):
        raise ValueError("energy trace mismatch")


def audit_repair(counters, updates):
    """Reconcile exclusive launch-cycle bins. Diagnostics overlap these bins."""
    c = counters
    if (any(type(v) is not int or v < 0 for v in c.values()) or c["issue"] != updates
            or c["gap"] != updates or c["two_clock_issues"] > updates
            or c["launch"] != sum(c[k] for k in ("issue", "gap", "edge_wait", "token_wait", "metadata_wait"))):
        raise ValueError("bad repair cycle accounting")
    return c["launch"]+c["drain"]+c["other"]


def compare(folder, series="pair"):
    from ssafpga import images
    versions = SERIES[series]
    print(f"v{versions[0]} / v{versions[1]}   FPGA ms, staged M/s, first s and repeat ms")
    names = list(timing_cases(series))
    if series in ("burst", "ii2", "window", "compact", "guard") and any(folder.glob(f"w7_{series}_*_bcr_repeat.json")):
        names.append("bcr_repeat")
    for name in names:
        a, b = [read(folder, v, name, series=series) for v in versions]
        match(a, b)
        for x, y in zip(a["trials"], b["trials"], strict=True):
            for version, row in zip(versions, (x, y)):
                if version < 23:
                    continue
                from ssafpga import w7
                parts = row["dram"] if a["supervisor"] else [row]
                if sum(part["repair_cycles"]["issue"] for part in parts) != row["updates"]:
                    raise ValueError("repair count differs from work count")
                cycles = sum(audit_repair(r["repair_cycles"], r["repair_cycles"]["issue"]) for r in parts)
                if cycles != round(row["repair_s"]*w7.PL_HZ):
                    raise ValueError("repair time differs from cycle count")
                for part in parts:
                    if part["repair_cycles"]["metadata_wait"] != part["metadata_stall_cycles"]:
                        raise ValueError("metadata stalls differ")
            for field in ("edge_reads", "metadata_reads"):
                if a["supervisor"]:
                    x_reads = sum(r[field] for r in x["dram"])
                    y_reads = sum(r[field] for r in y["dram"])
                else:
                    x_reads, y_reads = x[field], y[field]
                if series == "compact" and field == "metadata_reads":
                    if name == "escape60":
                        if not 0 < y_reads < x_reads:
                            raise ValueError("expected both inline and DDR repair records")
                    elif y_reads:
                        raise ValueError(f"{name} unexpectedly read repair records from DDR")
                elif x_reads != y_reads:
                    raise ValueError(f"{name} differs on {field}")
        print(name, *[f"{x}/{y}" for x, y in zip(stats(a), stats(b))])
    data = []
    for v in versions:
        variant = release(v)
        d = json.loads((folder/f"w7_{series}_{v}_energy.json").read_text())
        if (d["image"] != variant or d["server"] != v or d["transport"] != "10G UDP" or
                d["board"]["image_id"] != images.RELEASES[variant]):
            raise ValueError("wrong resident release")
        audit_window(d["staged"]["idle"])
        if series in ("window", "compact", "guard"):
            audit_window(d["staged"]["idle_after"])
        data.append(d)
    print("Idle W", *[d["staged"]["idle"]["board_W"] for d in data])
    cases = energy_cases(series)
    for name in (*cases, "session", "files"):
        session = name == "session"
        a, b = [d["staged"][name] if name in cases else d[name] for d in data]
        if {k:v for k,v in a.items() if k!="trials"} != {k:v for k,v in b.items() if k!="trials"}:
            raise ValueError(f"{name} settings differ")
        if len(a["trials"]) != (4 if session else 3):
            raise ValueError(f"{name} incomplete trials")
        for x, y in zip(a["trials"], b["trials"], strict=True):
            for key in ("board_meter", "board_channel", "board_events", "misses", "checked" if name in cases else "pins"):
                if x[key] != y[key]:
                    raise ValueError(f"{name} differs on {key}")
            if series in ("ii2", "window", "compact", "guard") and name in cases:
                if x["updates"] != y["updates"]:
                    raise ValueError(f"{name} updates differ")
                for version, row in zip(versions, (x, y)):
                    if version >= 23:
                        audit_repair(row["repair_cycles"], row["updates"])
            for r in (x, y):
                audit_window(r, session=session)
        def summarize(d):
            rows = d["trials"][int(session):]
            rate = median(r["board_events"]/r["board_window_s"] for r in rows)
            nj = median(r["board_J_per_event"] for r in rows)*1.e9
            w = median(r["board_W"] for r in rows)
            latency = ""
            if "end_to_end_s" in rows[0]:
                latency = f" {median(r['end_to_end_s'] for r in rows):.4f} s end to end"
            return f"{rate/1e6:.3f} M/s {w:.3f} W {nj:.2f} nJ{latency}"
        print(name, summarize(a), "/", summarize(b))
        if series in ("window", "compact", "guard") and not session:
            def incremental(d, case):
                idle = (d["staged"]["idle"]["board_W"] + d["staged"]["idle_after"]["board_W"])/2
                return median((r["board_W"]-idle)*r["board_window_s"]*1e9/r["board_events"]
                              for r in case["trials"])
            print("  DC above idle nJ/event", *(f"{incremental(d, case):.2f}" for d, case in zip(data, (a,b))))
        if series in ("ii2", "window", "compact", "guard") and name in cases and b["trials"][0]["updates"]:
            counters = [row["repair_cycles"] for row in b["trials"]]
            print(f"   v{versions[1]} cycles/update", *(f"{k}={median(c[k]/c['issue'] for c in counters):.3f}"
                                          for k in counters[0] if k not in ("issue", "gap")))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("folder", nargs="?", type=Path, default=ROOT/"study/results")
    ap.add_argument("--series", choices=SERIES, default="pair", help="pair compares v19/v20, quad compares v20/v21, burst compares v21/v22, ii2 compares v22/v23, window compares v23/v24, compact compares v24/v25, guard compares v25/v26")
    ap.add_argument("--measure", type=int, choices=FLAGS)
    ap.add_argument("--part", choices=("timings", "energy", "both"), default="both")
    ap.add_argument("--board-meter", default="auto")
    args = ap.parse_args()
    if args.measure:
        if args.measure not in SERIES[args.series]:
            ap.error(f"--series {args.series} expects versions {SERIES[args.series]}")
        from stage3.w7_memory_cases import generate
        generate(ROOT/MODELS)
        if args.series in ("burst", "ii2", "window", "compact", "guard"):
            coupled_egfr(ROOT/MODELS/"egfr5.net")
        args.folder.mkdir(exist_ok=True, parents=True)
        if args.part != "energy":
            timings(args.folder.resolve(), args.measure, args.series)
        if args.part != "timings":
            energy(args.folder.resolve(), args.measure, args.board_meter, args.series)
    else:
        compare(args.folder, args.series)
