"""Write deterministic synthetic .net inputs for the W7 memory stress tests.

Generate before starting the file-to-result timer. Both images must see
the same files. The five-bank case uses four banks on v15.
"""
import argparse
import asyncio
import json
import os
from pathlib import Path
import sys
import tempfile
import time


def generate(folder):
    folder.mkdir(exist_ok=True, parents=True)
    for name, species, channels in (
        # Every change of the bound touches one long contiguous CSR row.
        ("repair", ["1 A 20000"], ("1 0 0.002" for _ in range(16384))),
        # Full-width decays exercise adjacent spill records and changing masses.
        ("decay40", ["1 A 40000"], ("1 0 0.0005" for _ in range(40960))),
        ("decay60", ["1 A 40000"], ("1 0 0.0005" for _ in range(61440))),
        # Same total decay rate as decay60. Only the first block fires,
        # while the other 14 blocks still participate in every repair.
        ("repair60", ["1 A 40000"],
         ("1 0 0.0075" if j<4096 else "1 0 0" for j in range(61440))),
        # A reads every record. The B and C dependency rows take opposite
        # halves of each external pair and cannot reuse adjacent reads.
        ("stride60", ["1 A 4000", "2 B 4500", "3 C 4500"],
         (f"1,{2+j%2} 0 1e-7" for j in range(61440))),
        # Interleave inline A+B, A+C, A+A and DDR escapes A+C+C.
        ("escape60", ["1 A 4000", "2 B 4500", "3 C 4500"],
         (("1,2 0 1e-7", "1,3 0 1e-7", "1,1 0 2e-7", "1,3,3 0 5e-11")[j%4]
          for j in range(61440))),
        # Odd length leaves half a line unused. Alternate reactants and rates
        # so a stale or swapped half-record changes the computed repair.
        ("mixed", ["1 A 4000", "2 B 5000", "3 C 6000"],
         (f"{j%3+1} 0 0.000{3+j%5}" for j in range(32769))),
        # 128 all-cold, single-group blocks at capacity 64.
        ("short8", [f"{j+1} A{j} 100000" for j in range(128)],
         (f"0 {j%128+1} 10" for j in range(8192))),
        # Equal-weight blocks, 20% cold with four banks, all hot with five.
        ("five", [f"{j+1} A{j} 100000" for j in range(128)],
         (f"0 {j%128+1} 10" for j in range(20480))),
    ):
        with (folder/f"{name}.net").open("w", encoding="ascii") as stream:
            print("begin species", *species, "end species", "begin reactions", sep="\n", file=stream)
            for index, channel in enumerate(channels, 1):
                print(index, channel, file=stream)
            print("end reactions", file=stream)


def verify(folder, variant, sweep=False):
    """Check changes in residency and stream state without re-uploading."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from ssafpga import Model, ddr, images, net
    from stage3.run_w7_ddr import validate
    from study.run_netstat import resolve

    link = net.Link()
    try:
        ddr.require_idle(link, variant)
        report = dict(image=variant, transport="10G UDP", cases=[])
        if sweep:
            # Exercise every cursor wrap, including non-multiples of four.
            # Keep the model and pins constant while changing the stream range.
            p = ddr.compile_model(Model.load(resolve("BCR")), .1, variant=variant)
            pins = p.pins[:4]
            case = dict(model="BCR", T=.1, ticket=p.ticket, upload=ddr.upload(link, p), runs=[])
            for slots in range(1, 17):
                first = 16 if slots % 2 else 32
                ref = p.lane.run(slots, 79, first=first, deferred=True)
                row, counts = ddr.run(link, p, 79, slots, pins, first=first)
                validate(row, counts, ref, p.sizes)
                case["runs"].append(dict(seed=79, first=first, slots=slots, **row))
                print("PASS", slots, row["events"], "events", round(row["run_s"], 6), "s")
            report["cases"].append(case)
            ddr.require_idle(link, variant)
            return report
        cases = [(resolve("BCR"), .1), (folder/"repair.net", .1), (folder/"five.net", .5)]
        if variant in images.WIDE_IMAGES:
            cases.extend([(folder/"mixed.net", .05), (folder/"decay60.net", .02)])
            cases.append((folder/"stride60.net", .04))
        if variant in (images.W7_DDR_COMPACT, images.W7_DDR_GUARD):
            cases.append((folder/"escape60.net", .04))
        for path, horizon in cases:
            p = ddr.compile_model(Model.load(path), horizon, variant=variant)
            case = dict(model=path.stem, T=horizon, slots=16, ticket=p.ticket,
                        upload=ddr.upload(link, p), runs=[])
            for seed in (73, 79, 89):
                reference = p.lane.run(16, seed, deferred=True)
                for pins in (p.pins[:4], p.pins, p.pins[:1], p.pins[:2], []):
                    row, counts = ddr.run(link, p, seed, 16, pins)
                    validate(row, counts, reference, p.sizes)
                    if variant in images.WIDE_IMAGES:
                        external = (path.stem == "escape60" if variant in (images.W7_DDR_COMPACT, images.W7_DDR_GUARD)
                                    else path.stem in ("mixed", "decay60", "stride60"))
                        if bool(row["metadata_reads"]) != external:
                            raise RuntimeError(f"unexpected external repair traffic for {path.stem}")
                        if variant in images.PREFETCH_IMAGES and external and (row["peak_metadata_reads"] < 2 or not row["mixed_reads"]):
                            raise RuntimeError(f"no concurrent repair reads for {path.stem}")
                    case["runs"].append(dict(seed=seed, **row))
                print("PASS", path.stem, seed, "five consecutive launches", flush=True)
            if variant in images.WIDE_IMAGES and not all(any(r[k] for r in case["runs"]) for k in ("early_searches", "overlap_rounds")):
                raise RuntimeError(f"no concurrent cold selection for {path.stem}")
            if variant in images.II2_IMAGES and path.stem == "repair":
                if any(not r["repair_cycles"]["two_clock_issues"] for r in case["runs"]):
                    raise RuntimeError("local rows did not issue at interval two")
            if variant in images.BURST_IMAGES and variant not in (images.W7_DDR_COMPACT, images.W7_DDR_GUARD) and path.stem == "stride60":
                if max(r["peak_metadata_reads"] for r in case["runs"]) != 7:
                    raise RuntimeError("strided dependency rows did not exercise all seven read credits")
            report["cases"].append(case)
        ddr.require_idle(link, variant)
        return report
    finally:
        link.close()


def verify_soak(folder, variant, output):
    """Repeat the full 1,024-trajectory decay workload and retain any first fault."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from ssafpga import Model, ddr, net
    from stage3.run_w7_ddr import validate

    program = ddr.compile_model(Model.load(folder/"decay60.net"), .02, variant=variant)
    pins = program.pins[:5]
    link = net.Link()
    report = dict(image=variant, model="decay60", transport="10G UDP", T=.02, slots=16,
                  ticket=program.ticket, pins=pins, runs=[])
    try:
        ddr.require_idle(link, variant)
        ddr.upload(link, program)
        refs = {}
        for repeat in range(8):
            for seed in (73, 79, 89):
                for first in range(0, 1024, 16):
                    if not repeat:
                        refs[seed, first] = program.lane.run(16, seed, first=first, deferred=True)
                    trial = dict(repeat=repeat, seed=seed, first=first)
                    report["runs"].append(trial)
                    try:
                        row, final = ddr.run(link, program, seed, 16, pins, first=first)
                        validate(row, final, refs[seed, first], program.sizes)
                    except Exception as exc:
                        trial["error"] = str(exc)
                        output.write_text(json.dumps(report, allow_nan=False)+"\n")
                        trial["temperature"] = ddr.temperature(link, variant=variant)
                        output.write_text(json.dumps(report, allow_nan=False)+"\n")
                        raise
                    trial.update({k: row[k] for k in ("checked", "events", "candidates", "updates",
                                                       "thermal_before", "thermal_after", "recalibrated")})
                print("PASS", repeat, seed, "1024 trajectories", flush=True)
        ddr.require_idle(link, variant)
        return report
    finally:
        link.close()


async def verify_session(variant):
    """Exercise two groups per call and force a stale-model retry between calls."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    import numpy as np
    from ssafpga import Model, Preferences, Session, ddr, images, net, supervise, w7
    from stage3.bench_w7_ddr import moments
    from study.run_netstat import resolve

    link = net.Link()
    old = w7.DDR_IMAGES, supervise.LOG, os.environ.get("SSA_MODEL_CACHE")
    try:
        ddr.require_idle(link, variant)
        w7.DDR_IMAGES = (variant,)
        prefs = Preferences(devices=("board",), n=32, order=2, threads=2, metering="off")
        path = resolve("BCR")
        job = Session(path, .1, prefs)
        data = []
        with tempfile.TemporaryDirectory() as tmp:
            supervise.LOG = Path(tmp)/"rates.jsonl"
            os.environ["SSA_MODEL_CACHE"] = tmp
            for i, seed in enumerate((73, 79, 89, 73)):
                if i == 2:
                    ddr.upload(link, ddr.compile_model(Model.load(resolve("multisite2")), 1., 64, variant))
                t0 = time.perf_counter()
                result = await job.run_async(seed)
                json.dumps(result.to_json())
                wall = time.perf_counter()-t0
                program = ddr.compile_model(Model.load(path), .1, 4096, variant)
                refs = [program.lane.run(16, seed, first=k, deferred=True) for k in (0, 16)]
                ref = moments(np.asarray(refs[0]["final"]+refs[1]["final"]))
                work = sum(c["work"] for c in result.chunks)
                upload = sum(c["w7"]["upload_s"] for c in result.chunks)
                if work != sum(r["events"] for r in refs) or result.n != 32:
                    raise RuntimeError("session event or trajectory count mismatch")
                if any(c["w7"]["image_id"] != images.RELEASES[variant] for c in result.chunks):
                    raise RuntimeError("session used a different image")
                if i and (upload > 0) != (i == 2):
                    raise RuntimeError("unexpected session model upload")
                delta = {}
                for k in ("mean", "var"):
                    values = result.at()["stats"][k]
                    np.testing.assert_allclose(values, ref[k], atol=1e-7, rtol=1e-11)
                    delta[k] = float(np.max(np.abs(values-ref[k])))
                data.append(dict(seed=seed, events=work, upload_s=upload, end_to_end_s=wall,
                                 max_error=delta, other_model_staged=i == 2))
                print("PASS", seed, work, "events", round(upload, 6), "s upload")
        ddr.require_idle(link, variant)
        return dict(image=variant, transport="10G UDP", model="BCR", T=.1, n=32, trials=data)
    finally:
        link.close()
        w7.DDR_IMAGES, supervise.LOG, cache = old
        if cache is None:
            os.environ.pop("SSA_MODEL_CACHE", None)
        else:
            os.environ["SSA_MODEL_CACHE"] = cache


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    release = parser.add_mutually_exclusive_group()
    for name, description in (("flow", "v17 continuous issue"), ("wide", "v18 large models"),
                              ("prefetch", "v19 concurrent repair prefetch"), ("pair", "v20 paired cold search"),
                              ("quad", "v21 four-way cold search"), ("burst", "v22 pipelined repair"),
                              ("ii2", "v23 two-clock repair"), ("window", "v24 32-token repair"),
                              ("compact", "v25 compact records and group selector"),
                              ("guard", "v26 first fault, bank enables and short selection")):
        release.add_argument("--"+name, action="store_const", dest="release", const=name, help=description)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--sweep", action="store_true", help="verify BCR at each slot count instead of pin stress")
    mode.add_argument("--soak", action="store_true", help="repeat three 1024-trajectory decay cases eight times")
    mode.add_argument("--session", action="store_true", help="verify async session and stale model recovery")
    parser.add_argument("--verify", type=Path, metavar="JSON",
                        help="also stress the resident board over 10G and save validated runs")
    args = parser.parse_args()
    if (args.sweep or args.session or args.soak) and not args.verify:
        parser.error("--sweep, --soak and --session require --verify JSON")
    if args.soak and args.release not in ("window", "compact", "guard"):
        parser.error("--soak requires --window, --compact or --guard")
    folder = Path(__file__).resolve().parent/"build"/"w7_memory_cases"
    generate(folder)
    if args.verify:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        from ssafpga import images
        variant = getattr(images, "W7_DDR_" + (args.release or "pipe").upper())
        if args.soak:
            report = verify_soak(folder, variant, args.verify)
        elif args.session:
            report = asyncio.run(verify_session(variant))
        else:
            report = verify(folder, variant, args.sweep)
        args.verify.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
