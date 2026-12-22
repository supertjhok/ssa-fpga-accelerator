"""Matched, metered v19 supervisor runs. Requires idle W7 v21, CH1 and both Windows counters."""
import json
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory
from time import perf_counter, sleep

import numpy as np

from ssafpga import Model, Session, StopRule, Preferences, ddr, images, net, supervise
from ssafpga.gpp import GPP3323
from energy import Rapl, Nvml

MODEL = Path(__file__).with_name("v19_competition.net")
VARIANT = images.W7_DDR_QUAD


def sample(session, seed):
    start = perf_counter()
    r = session.run(seed)
    payload = json.dumps(r.to_json(), default=float, allow_nan=False)
    end = perf_counter()
    return start, end, r, len(payload)


def summary(call):
    start, end, r, size = call
    d = r.profile["stopping"]
    if r.n != 4096 or d["status"] != "reached" or [x["n"] for x in d["looks"]] != [1024, 2048, 4096]:
        raise RuntimeError("unexpected stopping schedule")
    events = sum(c["work"] for c in r.chunks)
    a, b, c = r.stats["mean"]
    # For this network B+C counts accepted firings, and A+B+2C is conserved.
    if abs(events - r.n * (b+c)) > .0001 or abs(a+b+2*c-100000) > 1e-6:
        raise RuntimeError("event counter or conservation failed, check the hybrid.exe build")
    chunks = []
    for q in r.chunks:
        rec = {k: q[k] for k in ("n", "seed", "first", "work")}
        if "w7" in q:
            rec.update({k: q["w7"][k] for k in ("jobs", "retries", "upload_s", "image_id",
                                               "warm_tables", "recalibrations", "run_s")})
            if rec["image_id"] != images.RELEASES[VARIANT]:
                raise RuntimeError("unexpected FPGA image")
        if "cuda" in q:
            rec.update({k: q["cuda"][k] for k in ("persistent", "sim_wall_s", "gpu")})
        chunks.append(rec)
    return dict(engine=r.plan.label(), seed=r.provenance["seed"], events=int(events), n=r.n,
                analysis_s=r.profile["analysis_s"], setup_s=r.profile["setup_s"],
                execution_s=r.wall_s, end_to_end_s=end-start, json_bytes=size,
                looks=d["looks"], mean=r.stats["mean"].tolist(), variance=r.stats["var"].tolist(), chunks=chunks)


def timed(device, persistent, meter, folder):
    name = "gpu_one_shot" if device == "gpu" and not persistent else device
    supervise.LOG = folder / (name + ".jsonl")
    prefs = Preferences(n=8192, threads=20, stopping=StopRule(500., batch=1024), devices=(device,),
                        order=2, persistent_cuda=persistent, metering="off")
    cold_start = perf_counter()
    with Session(MODEL, 1., prefs) as session:
        cold = sample(session, 73)
        result = dict(first_file_to_json_s=cold[1]-cold_start, first=summary(cold), windows=[])
        if device == "gpu" and cold[2].chunks[0]["cuda"]["persistent"] != persistent:
            raise RuntimeError("missing CUDA worker")
        repeats = 1 if device == "board" else 4
        for j in range(3):
            before = meter.joules() if device != "board" else None
            start = perf_counter()
            calls = [sample(session, 101 + 4*j + i) for i in range(repeats)]
            end = perf_counter()
            audit = {}
            if device == "board":
                reading = meter.measure(start, end, 0)
                if reading["board_coarse"]:
                    raise RuntimeError("insufficient CH1 samples")
                joules = reading["board_gross_J"]
                samples = meter.samples.copy()
                left = max(i for i, v in enumerate(samples) if v.t <= start)
                right = next(i for i, v in enumerate(samples) if v.t >= end)
                audit.update(samples=[[v.t-start, v.volts, v.amps, v.watts] for v in samples[left:right+1]],
                             max_gap_s=reading["board_max_gap_s"])
            else:
                after = meter.joules()
                joules = after - before
                audit.update(before_J=before, after_J=after)
            rows = [summary(c) for c in calls]
            events = sum(r["events"] for r in rows)
            if joules <= 0 or events <= 0:
                raise RuntimeError("empty measurement")
            result["windows"].append(dict(calls=rows, elapsed_s=end-start, events=events, gross_J=joules,
                watts=joules/(end-start), nJ_event=1e9*joules/events, Mevent_s=1e-6*events/(end-start),
                execution_s=sum(r["execution_s"] for r in rows)/repeats, end_to_end_s=(end-start)/repeats, **audit))
        keys = ("execution_s", "end_to_end_s", "Mevent_s", "nJ_event", "watts")
        result["medians"] = {k: median(w[k] for w in result["windows"]) for k in keys}
        print(name, result["first_file_to_json_s"], result["medians"], flush=True)
        return result


def main():
    link = net.Link()
    try:
        ddr.require_idle(link, VARIANT)
    finally:
        link.close()
    out = dict(model=MODEL.name, T=1, threads=20, batch=1024, cap=8192, atol=500, confidence=.95,
               domains=dict(cpu="RAPL CPU package", gpu="NVML GPU board", board="GPP-3323 CH1 DC input"))
    cpu, gpu = Rapl(), Nvml()
    with TemporaryDirectory() as tmp:
        for name, meter in (("cpu", cpu), ("gpu_one_shot", gpu), ("gpu", gpu)):
            sleep(1.)
            out[name] = timed("cpu" if name == "cpu" else "gpu", name != "gpu_one_shot", meter, Path(tmp))
        for one, warm in zip(out["gpu_one_shot"]["windows"], out["gpu"]["windows"]):
            for a, b in zip(one["calls"], warm["calls"]):
                if any(a[k] != b[k] for k in ("seed", "events", "mean", "variance", "looks")):
                    raise RuntimeError("persistent CUDA changed results")
        with GPP3323() as supply:
            out["board"] = timed("board", True, supply, Path(tmp))
    # Independent bit-exact replay of one full metered call, outside all energy windows.
    program = ddr.compile_model(Model.load(MODEL), 1., variant=VARIANT, cache=False)
    call = out["board"]["windows"][0]["calls"][0]
    ref = [program.lane.run(16, call["seed"], first=i, deferred=True) for i in range(0, call["n"], 16)]
    samples = np.concatenate([r["final"] for r in ref])
    np.testing.assert_allclose(call["mean"], samples.mean(axis=0), rtol=1e-12)
    np.testing.assert_allclose(call["variance"], samples.var(axis=0, ddof=1), rtol=1e-12)
    if sum(r["events"] for r in ref) != call["events"]:
        raise RuntimeError("W7 event count differs from C")
    out["c_replay"] = dict(seed=call["seed"], events=call["events"], n=call["n"])
    path = MODEL.parent / "results/v19_metered.json"
    path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
