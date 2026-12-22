"""Matched fixed-size v19 ensembles. Run python -m study.cuda_mfk_measure [--board | --tighter | --powered]."""
import argparse
from contextlib import ExitStack
import json
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory
from time import perf_counter, sleep

from ssafpga import Model, Preferences, Session, StopRule, ddr, images, net, supervise
from ssafpga.cuda_mfk import CudaMfk
from ssafpga.engines import MfkSsa, Problem
from ssafpga.gpp import GPP3323
from study.v19_measure import MODEL, sample
from energy import Nvml, Rapl

OUT = MODEL.parent / "results"
VARIANT = images.W7_DDR_QUAD


def audit(n, mean, counter=None):
    a, b, c = mean
    events = round(n * (b + c))
    if (abs(a + b + 2*c - 100000) > 1e-6 or abs(n * (b+c) - events) > 1e-4
            or (counter is not None and counter != events)):
        raise RuntimeError("event count or conservation failed")
    return events


def direct(engine, p, n, seed):
    chunk = engine.run(p, n, seed)
    m = chunk.mom
    row = dict(seed=seed, mean=m.mean.tolist(), var=m.var.tolist(), execution_s=chunk.wall_s,
               steps=chunk.info["mfk_steps"], ssa=chunk.info["ssa_events"])
    row["events"] = audit(n, m.mean, chunk.info.get("represented_events"))
    json.dumps(row, allow_nan=False)
    return row


def supervised(session, n, seed, hybrid):
    _, _, r, _ = sample(session, seed)
    row = dict(seed=seed, mean=r.stats["mean"].tolist(), var=r.stats["var"].tolist(),
               execution_s=r.wall_s, analysis_s=r.profile["analysis_s"], engine=r.plan.label())
    if r.n != n:
        raise RuntimeError("ensemble size changed")
    if "gpu_policy" in r.profile:
        row["policy"] = r.profile["gpu_policy"]
        hybrid = row["policy"]["choice"] == "mfk_ssa"
    fallback = False
    if hybrid:
        check = r.bias_check
        parts = r.profile["mfk_ssa"]
        fallback = check.get("fallback_used", False)
        if not check["pass"] and not fallback:
            raise RuntimeError(f"unvalidated output: {check}")
        row.update(status=check["status"], fallback=fallback, tolerance=check["limit"])
        row.update(check_s=check["added_wall_s"], check_n=check["exact_n"], upper=check["worst_upper"],
                   reference=check["check_chunks"][0]["engine"], production_s=sum(q["wall_s"] for q in parts),
                   steps=sum(q["mfk_steps"] for q in parts), ssa=sum(q["ssa_events"] for q in parts))
        counter = sum(q["represented_events"] for q in parts) if "represented_events" in parts[0] else None
    if not hybrid or fallback:
        counter = sum(q["work"] for q in r.chunks)
        if "cuda" in r.chunks[0]:
            cuda = r.chunks[0]["cuda"]
            if not cuda["persistent"]:
                raise RuntimeError("missing exact CUDA worker")
            row.update(gpu=cuda["gpu"])
        if "direct" in r.chunks[0]:
            row.update(direct=r.chunks[0]["direct"])
        if "w7" in r.chunks[0]:
            w7 = r.chunks[0]["w7"]
            row.update({k: w7[k] for k in ("jobs", "run_s", "retries", "image_id", "warm_tables",
                                           "candidates", "hits", "misses", "recalibrations", "active_lanes",
                                           "load_s", "selector") if k in w7})
    row["events"] = audit(n, row["mean"], counter)
    return row


def measure(folder, device, mode, n, repeats, meters, supply=None, tolerance=.4, power=None, board_image="auto"):
    tag = f"{device}_{mode}_{n}"
    supervise.LOG = folder / (tag + ".jsonl")
    with ExitStack() as stack:
        sleep(.5)
        cold = perf_counter()
        if mode == "production":
            p = Problem(Model.load(MODEL), 1.)
            engine = stack.enter_context(CudaMfk()) if device == "gpu" else MfkSsa()

            def call(seed):
                return direct(engine, p, n, seed)
        else:
            hybrid = mode in ("checked", "auto")
            prefs = Preferences(n=n, threads=20, order=2, metering="off", devices=(device,),
                                board_image=board_image,
                                mfk_ssa=hybrid, mfk_device="gpu-auto" if mode == "auto" else device if hybrid else "cpu",
                                accuracy=tolerance if hybrid else 0., pilot_s=.25,
                                check_power=power, fallback_max=1e6 if mode == "checked" and tolerance < .4 else 5.,
                                stopping=None if hybrid else StopRule(500., batch=n))
            session = stack.enter_context(Session(MODEL, 1., prefs))

            def call(seed):
                return supervised(session, n, seed, hybrid)

        first = call(73)
        result = dict(first_file_to_json_s=perf_counter()-cold, first=first, repeats=repeats, windows=[])
        for j in range(3):
            before = {k: m.joules() for k, m in meters.items()}
            start = perf_counter()
            base = 101 + j * max(16, repeats)
            rows = [call(base + i) for i in range(repeats)]
            end = perf_counter()
            after = {k: m.joules() for k, m in meters.items()}
            elapsed = end - start
            events = sum(q["events"] for q in rows)
            energy = {k: after[k]-v for k, v in before.items()}
            if supply:
                reading = supply.measure(start, end, 0)
                if reading["board_coarse"]:
                    raise RuntimeError("insufficient CH1 samples")
                energy["board"] = reading["board_gross_J"]
                samples = supply.samples.copy()
                left = max(i for i, v in enumerate(samples) if v.t <= start)
                right = next(i for i, v in enumerate(samples) if v.t >= end)
            if min(energy.values()) <= 0 or events <= 0:
                raise RuntimeError("empty measurement")
            window = dict(first_seed=base, elapsed_s=elapsed, events=events, before_J=before, after_J=after,
                          gross_J=energy, W=energy[device]/elapsed, nJ_event=energy[device]*1e9/events,
                          Mevent_s=1e-6*events/elapsed, end_to_end_s=elapsed/repeats,
                          execution_s=sum(q["execution_s"] for q in rows)/repeats,
                          calls=rows if repeats <= 16 else [rows[0], rows[-1]])
            if supply:
                window.update(samples=[[v.t-start, v.volts, v.amps, v.watts] for v in samples[left:right+1]],
                              max_gap_s=reading["board_max_gap_s"])
            if mode == "checked" or (mode == "auto" and all("check_s" in x for x in rows)):
                for key in ("check_s", "production_s"):
                    window[key] = sum(q[key] for q in rows)/repeats
                window["fallbacks"] = sum(q["fallback"] for q in rows)
                window["worst_upper"] = {s: max(q["upper"][s] for q in rows) for s in ("mean", "var")}
            if device == "gpu":
                window["package_plus_card_nJ_event"] = sum(energy.values())*1e9/events
            result["windows"].append(window)
        keys = ("W", "Mevent_s", "end_to_end_s", "execution_s", "nJ_event", "check_s", "production_s",
                "package_plus_card_nJ_event")
        result["medians"] = {k: median(w[k] for w in result["windows"]) for k in keys if k in window}
        print(tag, result["first_file_to_json_s"], result["medians"], flush=True)
        return tag, result


def idle():
    """Capture a separate loaded-idle CH1 baseline without subtracting it."""
    link = net.Link()
    try:
        ddr.require_idle(link, VARIANT)
        with GPP3323() as supply:
            start = perf_counter()
            sleep(6.)
            result = supply.measure(start, perf_counter(), 0)
        ddr.require_idle(link, VARIANT)
        result.update(image=hex(link.info()["image_id"]),
                      samples=[[v.t-start, v.volts, v.amps, v.watts] for v in supply.samples])
        return result
    finally:
        link.close()


def probe():
    """Separate 10G counter capture outside the timing and power windows."""
    link = net.Link()
    try:
        ddr.require_idle(link, VARIANT)
        program = ddr.compile_model(Model.load(MODEL), 1., variant=VARIANT, cache=False)
        ddr.upload(link, program)
        rows = []
        for i in range(33):
            row, _ = ddr.run(link, program, 101, 16, program.pins, first=16*i)
            if i:
                rows.append(row)
        return dict(image=hex(link.info()["image_id"]), groups=len(rows), slots=16, seed=101,
                    first=16, sample=rows[0], totals={k: sum(q[k] for q in rows) for k in
                    ("events", "candidates", "hits", "misses", "descriptor_reads", "edge_reads",
                     "metadata_reads", "warm_tables", "run_s", "wall_s", "barriers", "updates")},
                    cycles={k: sum(q["scheduler_cycles"][k] for q in rows) for k in rows[0]["scheduler_cycles"]})
    finally:
        link.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--board", action="store_true")
    group.add_argument("--tighter", action="store_true")
    group.add_argument("--powered", action="store_true")
    args = parser.parse_args()
    board = args.board
    out = dict(model=MODEL.name, T=1., threads=20, order=2, hybrid_tolerance=.4,
               domains=dict(cpu="RAPL package", gpu="NVML card", board="GPP-3323 CH1"))
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        if board:
            out["idle"] = idle()
            out["probe"] = probe()
            print(out["probe"]["totals"], out["probe"]["cycles"], flush=True)
            with GPP3323() as supply:
                tag, result = measure(folder, "board", "exact", 4096, 1, {}, supply)
                out[tag] = result
        elif args.powered:
            out.update(hybrid_tolerance=.1, fallback_max=1e6, check_power=.95)
            meters = dict(cpu=Rapl(), gpu=Nvml())
            tag, result = measure(folder, "gpu", "checked", 32768, 10, meters, tolerance=.1, power=.95)
            out[tag] = result
        elif args.tighter:
            out.update(hybrid_tolerance=[.1, .05], fallback_max=1e6)
            meters = dict(cpu=Rapl(), gpu=Nvml())
            for tolerance, repeats in ((.1, 10), (.05, 3)):
                tag, result = measure(folder, "gpu", "checked", 32768, repeats, meters, tolerance=tolerance)
                out[f"{tag}_{tolerance}"] = result
        else:
            meters = dict(cpu=Rapl(), gpu=Nvml())
            for device, mode, n, repeats in (
                    ("gpu", "production", 4096, 1536), ("gpu", "exact", 4096, 12),
                    ("gpu", "checked", 4096, 12), ("gpu", "exact", 32768, 4),
                    ("gpu", "checked", 32768, 12), ("cpu", "exact", 4096, 3),
                    ("cpu", "production", 4096, 1), ("cpu", "checked", 4096, 1)):
                tag, result = measure(folder, device, mode, n, repeats, meters)
                out[tag] = result
        name = "cuda_mfk_board.json" if board else "cuda_mfk.json"
        if args.tighter:
            name = "cuda_mfk_tighter.json"
        if args.powered:
            name = "cuda_mfk_powered.json"
        (OUT / name).write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
