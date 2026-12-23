"""Published W7 holdouts. Time the loaded board or verify automatic dispatch over 10G."""
import argparse
import hashlib
import json
import os
from pathlib import Path
from statistics import median
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from study.w7_classifier import RELEASES, measure
from study.w7_selection import check
from ssafpga import Model, images, supervise as S
from ssafpga.w7_activity import classify

# Horizon and SHA-256 of the complete expanded input, before any model parsing.
CASES = {
    "fceri_ji": (10., "35f68c617cde3a6854f13e1fc15e6bd91c1c088a303cbbd22da00ca46e6f21d1"),
    "fceri_lyn_745": (10., "17a4cb2bd1829df5e41da73280dff239febf16144c154398681c41dd5e8017fc"),
    "fceri_fyn_archive": (10., "8715da714a0efb4cf658d9879ce9e32dd4436a9c218e18ae235d7a112bf81af4"),
    "fceri_fyn_lig": (10., "d9178aae8a639b986b962b6f87a5a407ba4c47165f99394fa18833068bcac38a"),
    "gen_Barua2009": (.05, "4917a592a23d7ae755eb81ada9ef255f73e74314bb1d524359be786b4ceb99d8"),
    "gen_JakSimple": (.05, "870481b88be5fc286e094b0caa9fcfa3fce439210ea9a261bfcff244bcce703d"),
    "gen_Barua2013": (100., "34ad9b4b4cbe90e3015463de12a49b587b85648a8e21a8eace36c2999d13820c"),
}


for stem in list(CASES):
    if stem.startswith("fceri_"):
        CASES[stem+"_long"] = (100., CASES[stem][1])


def summarize(name, auto, dense, sparse):
    """Keep the time-to-horizon and accepted-event comparisons distinct."""
    horizon, digest = CASES[name]
    for row in (auto, dense, sparse):
        if ((row["model"], row["T"], row["sha256"]) != (name, horizon, digest)
                or any(row[k] != auto[k] for k in ("species", "reactions", "initial_positive"))):
            raise ValueError(f"unmatched inputs for {name}")
    if dense["pins"] != sparse["pins"]:
        raise ValueError("different block pins")
    selected = 28 if auto["copy_profile"]["sparse"] else 27
    if (auto["planned"] != RELEASES[selected][0] or auto["first"] != 0 or auto["seed"] != 8011
            or auto["checked_moments"] != 2*auto["species"]):
        raise ValueError("invalid selection audit")
    results = {}
    for release, row in ((27, dense), (28, sparse)):
        variant, policy = RELEASES[release]
        trials = row["trials"]
        if (row["image_id"] != f'{images.RELEASES[variant]:08X}' or row["bounds"] != policy
                or [t["seed"] for t in trials] != [8011, 8101, 8123]
                or any(t["checked"] != row["species"]*16 or not 0 < t["events"] <= t["candidates"]
                       for t in trials)):
            raise ValueError(f"incomplete v{release} check")
        if release == selected and (auto["image_id"] != row["image_id"] or auto["bounds"] != policy
                                    or auto["events"] != trials[0]["events"]):
            raise ValueError("dispatch and forced run disagree")
        results[release] = dict(
            elapsed_s=median(t["elapsed_s"] for t in trials),
            host_events_s=median(t["events"]/t["elapsed_s"] for t in trials),
            device_events_s=median(t["events"]/t["run_s"] for t in trials),
            proposals_per_event=median(t["candidates"]/t["events"] for t in trials),
            scans_per_event=median(t["scans"]/t["events"] for t in trials))
    return dict(selected=selected, old_selection=28 if auto["copy_profile"]["mean"] <= 8 else 27,
                fastest=max(results, key=lambda k: results[k]["host_events_s"]),
                shortest=min(results, key=lambda k: results[k]["elapsed_s"]),
                medians=results, auto=auto, v27=dense, v28=sparse)


def report(directory, names, output):
    rows = []
    for name in names:
        record = summarize(name, *(json.loads((directory/f"{name}.{m}.json").read_text())
                                   for m in ("auto", 27, 28)))
        rows.append(record)
        print(name, record["selected"], record["fastest"], record["medians"])
    output.write_text(json.dumps(dict(path="10G", trajectories=16, warmup_seed=8000,
                                      records=rows), indent=2) + "\n")


def initial_bounds(nw, horizon):
    """Offline diagnostic only. Separate the effect of padding fixed species."""
    from dataclasses import replace
    from ssa_model.lane_b import LaneB
    lane = LaneB.compile(nw, horizon)
    sparse = replace(lane, sparse_bounds=True)
    changed = {i for c in lane.channels if c.mantissa for i, _ in c.changes}

    def rate(values):
        return sum(c.propensity(values) for c in lane.channels) / 2**lane.frac

    x = lane.initial
    high = [lane.upper(v) for v in x]
    return dict(actual=rate(x), legacy=rate(high), sparse=rate([sparse.upper(v) for v in x]),
                legacy_exact_fixed=rate([v if i in changed else x[i] for i, v in enumerate(high)]))


def proposal_counts(directory, name, model, horizon):
    """Attribute first-seed proposals to channels in a matched offline C replay."""
    from ssafpga import ddr
    nw = model.network
    changed = {i for r in nw.reactions if r.c for i in r.net()}
    fast_empty = [r.order() == 1 and r.c == 1000 and not nw.x0[next(iter(r.reactants))]
                  for r in nw.reactions]
    fixed = [any(i not in changed for i in r.reactants) for r in nw.reactions]
    for release, (variant, bounds) in RELEASES.items():
        record = json.loads((directory/f"{name}.{release}.json").read_text())
        row = record["trials"][0]
        p = ddr.compile_model(model, horizon, variant=variant, bounds=bounds)
        ref = p.lane.run(16, row["seed"], deferred=True, timeout=900)
        if (p.pins != record["pins"] or any(ref[k] != row[k] for k in ("events", "candidates", "updates"))
                or sum(ref["selected"]) != row["candidates"]):
            raise ValueError("unmatched reference replay")

        def count(mask):
            return sum(n for i, n in zip(p.order, ref["selected"], strict=True) if mask[i])

        print(name, release, dict(seed=row["seed"], proposals=row["candidates"],
                                 fixed_reactant=count(fixed), initially_empty_rate_1000=count(fast_empty),
                                 empty_rate_1000_channels=sum(fast_empty)), flush=True)


def run(directory, mode, names):
    for name in names:
        horizon, digest = CASES[name]
        path = directory / (name.removesuffix("_long") + ".net")
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"network hash mismatch for {name}")
        model = Model.load(path)
        nw = model.network
        if mode == "diagnose":
            print(name, initial_bounds(nw, horizon))
            continue
        if mode == "replay":
            proposal_counts(directory, name, model, horizon)
            continue
        print(mode, name, horizon, flush=True)
        if mode == "auto":
            profile = classify(nw, horizon)
            expected = RELEASES[28 if profile["sparse"] else 27]
            # JI fits the array. An unaligned exact schedule requests DDR.
            row = check(name, horizon, name.removesuffix("_long") == "fceri_ji", *expected, True, model=model)
            if any(row["copy_profile"][k] != profile[k] for k in ("sparse", "score", "reason")):
                raise ValueError("planner disagrees with network profile")
        else:
            row = measure(model, horizon, int(mode))
        row.update(model=name, T=horizon, sha256=digest, species=len(nw.x0),
                   reactions=len(nw.reactions), initial_positive=sorted(x for x in nw.x0 if x))
        (directory/f"{name}.{mode}.json").write_text(json.dumps(row, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("27", "28", "auto", "report", "diagnose", "replay"))
    parser.add_argument("names", nargs="*", help="optional subset of CASES")
    parser.add_argument("--directory", type=Path, default=Path("stage3/build/mixed"))
    parser.add_argument("--output", type=Path, default=Path("study/results/w7_holdout.json"))
    args = parser.parse_args()
    names = args.names or sorted(CASES, key=lambda k: k.startswith("gen_"))
    if not set(names) <= CASES.keys() or len(names) != len(set(names)):
        parser.error("expected distinct names from CASES")
    if args.mode == "report":
        report(args.directory, names, args.output)
        sys.exit()
    with TemporaryDirectory() as tmp:
        os.environ["SSA_MODEL_CACHE"] = str(args.directory.resolve()/"cache")
        S.LOG = Path(tmp)/"run.jsonl"
        run(args.directory, args.mode, names)
