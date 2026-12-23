"""Time W7 automatic image selection and execution on the ZC706 over 10G.

The default report is offline. --run permits automatic board reprogramming.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
from statistics import median
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from study.w7_classifier import load, RELEASES
from study.w7_holdout import CASES
from study.w7_selection import live
from ssafpga import Model, Preferences, Session, StopRule, ddr, ddr_cache, images, supervise as S
from ssafpga.moments import Moments

EXTRA = {
    "BCR": (.1, None), "egfr_net": (1., None), "fceri_gamma2": (10., None),
    "fceri_gamma2_long": (100., None), "ligand10": (10., None),
    "fceri_trimer": (100., "c5e23f6d4a6e478b47a4790844ded26027f1867c564942beac0a5260372e9152"),
}
ALL = {**EXTRA, **CASES}
SEEDS = (8011, 8101, 8123)


def model_for(name, directory):
    stem = name.removesuffix("_long")
    horizon, digest = ALL[name]
    if digest is None:
        model = load("fceri_gamma2", 10) if name == "ligand10" else load(stem, 1)
    else:
        path = directory/(stem+".net")
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"unexpected {path}")
        model = Model.load(path)
    return model, horizon


def dispatch(session, seed, before, *, overlap=False, parallel=False):
    start = perf_counter()
    result = session.run(seed)
    elapsed = perf_counter()-start
    (chunk,) = result.chunks
    info = chunk["w7"]
    planned = result.profile["board_images"][0]
    profile = planned["copy_profile"]
    variant, policy = RELEASES[28 if profile["sparse"] else 27]
    if parallel:
        variant = images.W7_DDR_PARALLEL
    elif overlap:
        variant = images.W7_DDR_OVERLAP
    if (planned["image"] != variant or info["image_id"] != images.RELEASES[variant]
            or live() != variant or info["path"] != "10G" or info["selector"] != "DDR"
            or planned["bounds"] != policy or info["bounds"] != policy
            or info["programmed"] != (variant != before) or result.n != 16
            or chunk["seed"] != seed or chunk["first"] != 0):
        raise RuntimeError((planned, info))
    row = dict(seed=seed, events=int(chunk["work"]), seconds=elapsed,
               candidates=info["hits"]+info["misses"], device_s=info["run_s"],
               programmed=info["programmed"], upload_s=info["upload_s"], cache=info["cache"],
               recalibrations=info.get("recalibrations", sum(r["recalibrated"] for r in info.get("dram", []))),
               image_id=f'{info["image_id"]:08X}', bounds=policy,
               pins=info["pins"], warm_tables=info["warm_tables"],
               misses=info["misses"], updates=info["updates"], repair_s=info["repair_s"],
               refinement=info.get("refinement"))
    for k in ("barriers", "scans", "patches", "repair_cycles", "block_profile", "parallel_repair"):
        if k in info:
            row[k] = info[k]
    return row, profile, result.stats, variant


def check_blocks(row, ref):
    """Reduce the independent C per-reaction audit into this call's physical pages."""
    blocks = row["block_profile"]
    start = 0
    for b, width in enumerate(blocks["sizes"]):
        end = start+width
        for field, reference in (("selections", "selected"), ("block_updates", "evaluated"),
                                 ("block_patches", "patched")):
            if blocks[field][b] != sum(ref[reference][start:end]):
                raise ValueError((row["seed"], field, b, "block mismatch"))
        start = end
    if start != len(ref["selected"]) or row["updates"] != ref["updates"]:
        raise ValueError("invalid repair coverage")
    if "parallel_repair" in row:
        for k in ("zero_products", "zero_patches"):
            if row["parallel_repair"][k] != ref[k]:
                raise ValueError((row["seed"], k, "zero bypass mismatch"))
    row["checked_blocks"] = len(blocks["sizes"])


def measure(name, directory, *, capture_layout=False, seeds=SEEDS, series=None, overlap=False, parallel=False):
    model, horizon = model_for(name, directory)
    nw = model.network
    rule = None
    if name.removesuffix("_long") in ("egfr_net", "fceri_ji"):
        # A partial exact schedule requests DDR for these array-sized cases.
        bound = sum((s.count(".")+1)*x for s, x in zip(nw.species, nw.x0))
        rule = StopRule(1., batch=16, bounds=(0., float(bound)))
    prefs = Preferences(n=16, devices=("board",), board_image="auto", accuracy=0.,
                        order=2, metering="off", stopping=rule, board_runs=series or 1)
    initial = live()
    print("starting", name, horizon, initial, flush=True)
    checks = []
    start = perf_counter()
    with Session(model, horizon, prefs) as session:
        snapshot = perf_counter()-start
        cold, first_profile, stats, variant = dispatch(session, seeds[0], initial, overlap=overlap, parallel=parallel)
        checks.append((cold, stats))
        print("first", name, cold, first_profile, flush=True)
        if series:
            for seed in seeds[1:]:
                row, again, stats, _ = dispatch(session, seed, variant, overlap=overlap, parallel=parallel)
                if again != first_profile:
                    raise RuntimeError("classifier changed within session")
                checks.append((row, stats))
    if not series:
        start = perf_counter()
        with Session(model, horizon, prefs) as session:
            reopen = perf_counter()-start
            fresh, profile, stats, _ = dispatch(session, seeds[0], variant, overlap=overlap, parallel=parallel)
            checks.append((fresh, stats))
            warm = []
            for seed in seeds:
                row, again, stats, _ = dispatch(session, seed, variant, overlap=overlap, parallel=parallel)
                if again != profile:
                    raise RuntimeError("classifier changed within session")
                checks.append((row, stats))
                warm.append(row)
    # C replay is outside all measured intervals. Match every accepted count,
    # candidate count, species mean and sample variance, including the first run.
    program = ddr.compile_model(model, horizon, variant=variant, bounds=cold["bounds"])
    layout = {}
    if capture_layout:
        if program.cache_status != "hit" or cold["cache"] != "miss":
            raise ValueError(f"expected a new cached layout for {name}")
        layout = dict(layout_pilot_s=program.plan["pilot"]["wall_s"],
                      layout=dict(pilot=program.plan["pilot"], plan_s=program.plan["plan_s"],
                                  chosen=program.plan["chosen"], sizes=program.sizes, ticket=program.ticket))
    replay_start = perf_counter()
    for seed in seeds:
        ref = program.lane.run(16, seed, deferred=True, timeout=900, repair_profile=overlap or parallel)
        x = np.asarray(ref["final"], dtype=float)
        for row, stats in checks:
            if row["seed"] != seed:
                continue
            if any(row[k] != ref[k] for k in ("events", "candidates")):
                raise ValueError((name, seed, "counter mismatch"))
            if overlap or parallel:
                check_blocks(row, ref)
            # Parallel merging rounds differently from NumPy at high means.
            # Require an exact match to the same reduction on the C samples.
            merged = Moments.merge_all([Moments.from_samples(slot[None, :]) for slot in x])
            for key, expected in (("mean", x.mean(0)), ("var", x.var(0, ddof=1))):
                np.testing.assert_array_equal(stats[key], getattr(merged, key))
                np.testing.assert_allclose(stats[key], expected, rtol=1e-12, atol=1e-8)
            row["checked_moments"] = 2*x.shape[1]
    replay_s = perf_counter()-replay_start
    print("verified", name, variant, first_profile["reason"], flush=True)
    if series:
        return dict(model=name, T=horizon, species=len(nw.x0), reactions=len(nw.reactions),
                    initial=initial, selected=variant, snapshot_s=snapshot, board_runs=series,
                    profile=first_profile, replay_s=replay_s, calls=[c for c, _ in checks], **layout)
    return dict(model=name, T=horizon, species=len(nw.x0), reactions=len(nw.reactions),
                initial=initial, selected=variant, stopping=bool(rule), snapshot_s=snapshot,
                reopen_s=reopen, first=cold, first_profile=first_profile,
                fresh=fresh, profile=profile, warm=warm, **layout)


def previous_winners():
    """Independent timing records, never passed to the planner."""
    folder = Path(__file__).resolve().parent/"results"
    paired = json.loads((folder/"w7_holdout.json").read_text())
    winners = {r["auto"]["model"]: RELEASES[r["fastest"]][0] for r in paired["records"]}
    controls = json.loads((folder/"w7_classifier.json").read_text())
    for r in controls["records"]:
        case = r["auto"]
        winners[case["model"] if case["ligand_scale"] == 1 else "ligand10"] = r["winner"]
    old = json.loads((folder/"w7_sparse_report.json").read_text())
    faster = max((27, 28), key=lambda v: old["fc100" if v == 27 else "v28T100"]
                 ["fceri_gamma2"]["median"]["M_s"])
    winners["fceri_gamma2_long"] = RELEASES[faster][0]
    return winners


def summarize(row, winners, *, seeds=SEEDS):
    name = row["model"]
    warm = row["warm"]
    chosen = row["selected"]
    if (row["T"] != ALL[name][0] or [r["seed"] for r in warm] != list(seeds)
            or any(r["programmed"] for r in (row["fresh"], *warm))
            or row["first"]["programmed"] != (row["initial"] != chosen)):
        raise ValueError(f"invalid schedule for {name}")
    for profile in (row["first_profile"], row["profile"]):
        if (RELEASES[28 if profile["sparse"] else 27][0] != chosen
                or not 0 <= profile["pilot_s"] <= profile["classifier_s"]):
            raise ValueError(f"inconsistent decision for {name}")
    for sample in (row["first"], row["fresh"], *warm):
        if (sample["image_id"] != f'{images.RELEASES[chosen]:08X}'
                or sample["bounds"] != ("sparse" if chosen == images.W7_DDR_SPARSE else "legacy")
                or sample["checked_moments"] != 2*row["species"]
                or not 0 < sample["device_s"] <= sample["seconds"]
                or not 0 <= sample["events"] <= sample["candidates"]):
            raise ValueError(f"incomplete execution for {name}")
    for k in ("seed", "events", "candidates"):
        if not row["first"][k] == row["fresh"][k] == warm[0][k]:
            raise ValueError(f"pilot or reuse changed stream for {name}")
    first_total = row["first"]["seconds"]+row["snapshot_s"]
    return dict(previous_winner=winners.get(name),
                warm_events_s=median(r["events"]/r["seconds"] for r in warm),
                warm_s=median(r["seconds"] for r in warm),
                device_events_s=median(r["events"]/r["device_s"] for r in warm),
                fresh_events_s=row["fresh"]["events"]/row["fresh"]["seconds"],
                first_total_s=first_total,
                first_events_s=row["first"]["events"]/first_total)


def report(directory, folder, output):
    rows = []
    winners = previous_winners()
    for name in ALL:
        row = json.loads((folder/(name+".json")).read_text())
        model, horizon = model_for(name, directory)
        key = ddr_cache.key(model.network, horizon, 4096)
        packed = ddr_cache.lookup(key, row["selected"], profile=row["profile"])
        if packed is None or row["model"] != name:
            raise ValueError(f"missing layout or record for {name}")
        row["layout_pilot_s"] = packed.plan["pilot"]["wall_s"] if row["first"]["cache"] == "miss" else 0.
        row.update(summarize(row, winners))
        rows.append(row)
    output.write_text(json.dumps(dict(path="10G", trajectories=16, records=rows), indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", action="store_true")
    parser.add_argument("--directory", type=Path, default=Path("stage3/build/mixed"))
    parser.add_argument("--folder", type=Path, default=Path("stage3/build/activity"))
    parser.add_argument("--output", type=Path, default=Path("study/results/w7_activity.json"))
    parser.add_argument("names", nargs="*")
    args = parser.parse_args()
    os.environ["SSA_MODEL_CACHE"] = str(args.folder.resolve()/"cache")
    if not args.run:
        report(args.directory, args.folder, args.output)
        sys.exit()
    args.folder.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as tmp:
        S.LOG = Path(tmp)/"run.jsonl"
        for name in args.names or ALL:
            record = measure(name, args.directory)
            (args.folder/(name+".json")).write_text(json.dumps(record, indent=2)+"\n")
