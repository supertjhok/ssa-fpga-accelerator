"""Check automatic dispatch and time both W7 releases over 10G.

Use '27' or '28' on the corresponding idle server. 'auto'
permits a supervisor image change. See docs/w7_ddr_sparse.md.
"""
import argparse
from dataclasses import replace
import json
import os
from pathlib import Path
from statistics import median
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from study.w7_ext import Model, source, ddr, images, net, S, validate
from study.w7_selection import check, live

CASES = [
    ("BCR", .1, 1, False, 27),
    ("egfr_net", 1., 1, True, 27),
    ("fceri_gamma2", 10., 1, True, 28),
    ("fceri_gamma2", 10., 10, False, 28),
]
RELEASES = {27: (images.W7_DDR_EXT, "legacy"), 28: (images.W7_DDR_SPARSE, "sparse")}


def load(name, scale):
    model = Model.load(source(name))
    if scale == 1:
        return model
    network = model.network
    if name != "fceri_gamma2" or not network.species[0].startswith("Lig("):
        raise ValueError("expected free ligand")
    x = network.x0.copy()
    x[0] *= scale
    updated = replace(network, x0=x)
    return Model(updated, model.path, _snapshot=updated)


def measure(model, horizon, release):
    variant, bounds = RELEASES[release]
    if live() != variant:
        raise RuntimeError("load the requested server first")
    program = ddr.compile_model(model, horizon, variant=variant, bounds=bounds)
    link = net.Link()
    try:
        ddr.require_idle(link, variant)
        ddr.upload(link, program)
        ddr.run(link, program, 8000, 16, program.pins)
        trials = []
        for seed in (8011, 8101, 8123):
            start = perf_counter()
            row, flat = ddr.run(link, program, seed, 16, program.pins)
            wall = perf_counter() - start
            validate(row, flat, program.lane.run(16, seed, deferred=True, timeout=900), program.sizes)
            sample = {k: row[k] for k in ("events", "candidates", "updates", "barriers", "scans",
                                          "run_s", "checked", "warm_tables", "recalibrated")}
            sample.update(seed=seed, elapsed_s=wall, retries=row["udp"]["retries"])
            trials.append(sample)
            print(release, sample, flush=True)
        return dict(image_id=f'{link.info()["image_id"]:08X}', bounds=bounds, pins=program.pins,
                    trials=trials)
    finally:
        link.close()


def run(mode, output):
    rows = []
    for name, horizon, scale, stopping, expected in CASES:
        print(name, horizon, scale, flush=True)
        model = load(name, scale)
        if mode == "auto":
            row = check(name, horizon, stopping, *RELEASES[expected], True, model=model)
        else:
            row = measure(model, horizon, int(mode))
        row.update(model=name, T=horizon, ligand_scale=scale, copies=sum(model.network.x0),
                   species=len(model.network.x0), reactions=len(model.network.reactions))
        rows.append(row)
        output.write_text(json.dumps(rows, indent=2) + "\n")


def report(directory, output):
    """Require matched launches and preserve all measured samples, including recalibrations."""
    groups = [json.loads((directory/f"classifier{mode}.json").read_text()) for mode in ("auto", 27, 28)]
    records = []
    for case, auto, dense, sparse in zip(CASES, *groups, strict=True):
        name, horizon, scale, _, _ = case
        for row in (auto, dense, sparse):
            if ((row["model"], row["T"], row["ligand_scale"]) != (name, horizon, scale)
                    or any(row[k] != auto[k] for k in ("copies", "species", "reactions"))):
                raise ValueError("unmatched input")
        if dense["pins"] != sparse["pins"]:
            raise ValueError("unmatched pinned blocks")
        times = {}
        for release, row in ((27, dense), (28, sparse)):
            variant, bounds = RELEASES[release]
            trials = row["trials"]
            if (row["image_id"] != f'{images.RELEASES[variant]:08X}' or row["bounds"] != bounds
                    or [t["seed"] for t in trials] != [8011, 8101, 8123]
                    or any(t["checked"] != 16*row["species"] for t in trials)):
                raise ValueError("incomplete verification")
            times[variant] = median(t["elapsed_s"] for t in trials)
            if auto["planned"] == variant and (auto["events"] != trials[0]["events"]
                    or auto["image_id"] != row["image_id"] or auto["bounds"] != bounds):
                raise ValueError("automatic execution disagrees with timed run")
        winner = min(times, key=times.get)
        records.append(dict(auto=auto, v27=dense, v28=sparse, median_elapsed_s=times,
                            winner=winner, selected_winner=winner == auto["planned"],
                            speedup=max(times.values())/min(times.values())))
    output.write_text(json.dumps(dict(path="10G", trajectories=16, warmup_seed=8000,
                                      records=records), indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("27", "28", "auto", "report"))
    parser.add_argument("output", type=Path)
    parser.add_argument("--inputs", type=Path, default=Path("stage3/build"))
    args = parser.parse_args()
    if args.mode == "report":
        report(args.inputs, args.output)
        sys.exit()
    with TemporaryDirectory() as tmp:
        os.environ["SSA_MODEL_CACHE"] = str(Path(tmp)/"cache")
        S.LOG = Path(tmp)/"run.jsonl"
        run(args.mode, args.output)
