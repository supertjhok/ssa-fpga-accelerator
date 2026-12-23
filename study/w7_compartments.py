"""Published, fixed-compartment W7 benchmarks. No image changes or network access by default."""
import argparse
from dataclasses import replace
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from time import perf_counter
from urllib.request import urlopen

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from ssafpga import Model, ddr, images, net
from study.w7_holdout_inputs import BASE, HUB
from study.w7_refine_board import SEEDS
from study.w7_selection import live
from stage3.run_w7_ddr import validate

# name: (source, source hash, expanded hash, horizon, BioNetGen output groups)
MODELS = {
    "ST": (BASE+"bionetgen/391732d6a2195b7b8a3ae2a343dae6eb4e639ef4/parsers/BNGParser/testModels/ST.bngl",
           "7c01edbf36ac66fc6d799fcc3d5d970e78626a3153cb599483b943d99467126b",
           "fbf981443b3806ed506ea659abaf7307ce3ce2d167b5d127b1f2656677c8f02e",
           200, ("TF_Dimer_CP", "TF_Dimer_NU", "P1_CP", "P1_NU", "Tot_P2")),
    "Sarabipour2024": (HUB+"Sarabipour2024/Unligated_VEGFR_model_20230831.bngl",
           "5afa78f68490c51354fc54116cbfb7c46123aa827e124027ced90f6168880fa1",
           "6492e586bda6d472262ec19c337022922ef9caac2dd8b9e2af4e9a6eab000852",
           1800, ("R2tots", "R2totRab4a5a", "R2totRab11a", "R2totRab7a")),
    "Sarabipour2025": (HUB+"Sarabipour2025/All_Lig_Traff_model_Bionetgen_20231016.bngl",
           "f016abdfbaddce6ed6212cd539d23d8b302e0ae5a100db23e532cd97371f5157",
           "da98017bd8a2e1b66dc20e67dd04c85a1ff46047c35a6fa390d260b49b557394",
           1800, ("R2_surf", "R2_Rab4a5a", "R2_Rab11a")),
}
VARIANTS = {29: images.W7_DDR_OVERLAP, 30: images.W7_DDR_PARALLEL}


def prepare(directory, name, perl, bng):
    directory.mkdir(parents=True, exist_ok=True)
    url, digest, expected, _, _ = MODELS[name]
    local = directory/(name+".bngl")
    if local.is_file():
        data = local.read_bytes()
    else:
        with urlopen(url, timeout=60) as resp:
            data = resp.read()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"unexpected source for {name}")
    lines = data.splitlines()
    end = next(i for i, line in enumerate(lines) if line.startswith(b"generate_network"))
    source = directory/("comp_"+name+".bngl")
    source.write_bytes(b"\r\n".join(lines[:end+1])+b"\r\n")
    with source.with_suffix(".log").open("wb") as log:
        subprocess.run([perl, bng, source.name], cwd=directory, stdout=log,
                       stderr=subprocess.STDOUT, check=True, timeout=180)
    if hashlib.sha256(source.with_suffix(".net").read_bytes()).hexdigest() != expected:
        raise ValueError(f"unexpected expansion for {name}")


def load(directory, name):
    _, _, expected, _, names = MODELS[name]
    path = directory/("comp_"+name+".net")
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"unexpected network for {name}")
    model = Model.load(path)
    if name == "Sarabipour2025":
        # The all-ligand archive defaults to no ligand. Use the VEGF165a
        # count documented alongside that parameter, keeping the full graph.
        nw = model.network
        if not nw.species[0].startswith("vegf165a(") or nw.x0[0]:
            raise ValueError("unexpected ligand index")
        model = Model(replace(nw, x0=[6843182, *nw.x0[1:]]), path)
    groups = {}
    for line in data.decode().split("begin groups")[1].split("end groups")[0].splitlines():
        if not line.strip():
            continue
        _, group, terms = line.split()[:3]
        if group in names:
            weights = np.zeros(len(model.network.x0), dtype=np.int64)
            for term in terms.split(","):
                mult, _, index = term.rpartition("*")
                weights[int(index)-1] += int(mult or "1")
            groups[group] = weights
    if set(groups) != set(names):
        raise ValueError("missing compartment readout")
    return model, np.stack([groups[k] for k in names])


def run_case(link, directory, name, version):
    model, weights = load(directory, name)
    url, _, sha, horizon, names = MODELS[name]
    variant = VARIANTS[version]
    ddr.require_idle(link, variant)
    start = perf_counter()
    p = ddr.compile_model(model, horizon, variant=variant, cache=False)
    compiled = perf_counter()
    ddr.upload(link, p)
    uploaded = perf_counter()
    calls, readouts, saved = [], [], []
    for seed in SEEDS:
        begin = perf_counter()
        row, final = ddr.run(link, p, seed, 16, p.pins)
        counts = np.asarray(final, dtype=np.int64).reshape(16, -1)
        readouts.append(counts @ weights.T)
        elapsed = perf_counter()-begin
        saved.append((row, final))
        calls.append(dict(seed=seed, seconds=elapsed, **{k: row[k] for k in
            ("events", "candidates", "updates", "patches", "repair_s", "run_s",
             "recalibrated", "pins", "warm_tables", "parallel_repair") if k in row}))
    values = np.concatenate(readouts)
    observables = {k: dict(mean=float(x.mean()), sd=float(x.std(ddof=1)), samples=x.tolist())
                   for k, x in zip(names, values.T, strict=True)}
    elapsed = perf_counter()-start
    # Audit the full set of returned populations, outside board timing.
    digest = hashlib.sha256()
    active = set()
    for seed, (row, final) in zip(SEEDS, saved, strict=True):
        ref = p.lane.run(16, seed, deferred=True, repair_profile=True, timeout=300)
        validate(row, final, ref, p.sizes)
        active.update(i for i, n in enumerate(ref["firings"]) if n)
        digest.update(np.asarray(final, dtype="<u4").tobytes())
    ddr.require_idle(link, variant)
    events = sum(c["events"] for c in calls)
    device = sum(c["run_s"] for c in calls)
    return dict(model=name, source=url, network_sha256=sha, T=horizon, version=version,
                image_id=f"{images.RELEASES[variant]:08X}", bounds=p.policy,
                species=len(model.network.x0), reactions=len(p.order), active=len(active),
                initial=model.network.x0, trajectories=len(SEEDS)*16, checked_populations=len(SEEDS)*16*len(p.lane.initial),
                final_sha256=digest.hexdigest(), ticket=p.ticket, compile_s=compiled-start,
                upload_s=uploaded-compiled, total_s=elapsed, device_s=device, events=events,
                events_s=events/elapsed, device_events_s=events/device, calls=calls, observables=observables)


def run(directory, folder, version):
    if live() != VARIANTS[version]:
        raise RuntimeError("expected the requested idle image")
    folder.mkdir(parents=True, exist_ok=True)
    link = net.Link()
    try:
        for name in MODELS:
            path = folder/f"{name}_{version}.json"
            if path.exists():
                raise FileExistsError(path)
            row = run_case(link, directory, name, version)
            path.write_text(json.dumps(row, indent=2, allow_nan=False)+"\n")
            print(name, version, row["events"], row["total_s"], row["events_s"], flush=True)
        if ddr.first_fault(link, VARIANTS[version]) is not None:
            raise ValueError("latched FPGA fault")
    finally:
        link.close()


def check(pair):
    a, b = pair
    for version, r in zip(VARIANTS, pair, strict=True):
        url, _, digest, horizon, groups = MODELS[r["model"]]
        if (r["version"] != version or r["image_id"] != f"{images.RELEASES[VARIANTS[version]]:08X}"
                or r["source"] != url or r["network_sha256"] != digest or r["T"] != horizon
                or r["trajectories"] != len(SEEDS)*16 or len(r["initial"]) != r["species"]
                or not 0 < r["active"] <= r["reactions"]
                or [c["seed"] for c in r["calls"]] != list(SEEDS)
                or r["checked_populations"] != len(SEEDS)*16*r["species"]
                or sum(c["events"] for c in r["calls"]) != r["events"]
                or sum(c["run_s"] for c in r["calls"]) != r["device_s"]
                or not 0 < r["device_s"] <= r["total_s"]
                or r["events"]/r["device_s"] != r["device_events_s"]
                or r["events"]/r["total_s"] != r["events_s"]
                or set(r["observables"]) != set(groups)):
            raise ValueError("invalid compartment run")
        for group in r["observables"].values():
            samples = np.asarray(group["samples"])
            if (samples.shape != (r["trajectories"],) or (samples < 0).any()
                    or samples.mean() != group["mean"]
                    or not np.isclose(samples.std(ddof=1), group["sd"], rtol=1e-12, atol=0)):
                raise ValueError("invalid compartment readout")
    if any(a[k] != b[k] for k in ("model", "initial", "ticket", "bounds", "reactions",
                                  "final_sha256", "observables", "events", "active")):
        raise ValueError("different compartment trajectories")
    for x, y in zip(a["calls"], b["calls"], strict=True):
        if any(x[k] != y[k] for k in ("candidates", "events", "updates", "patches")):
            raise ValueError("different compartment counts")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--directory", type=Path, default=Path("stage3/build/mixed"))
    ap.add_argument("--root", type=Path, default=Path("stage3/build/compartments"))
    ap.add_argument("--output", type=Path, default=Path("study/results/w7_compartments.json"))
    ap.add_argument("--perl", default="perl")
    ap.add_argument("--bng", default="bionetgen/bng-win/BNG2.pl")
    group = ap.add_mutually_exclusive_group()
    group.add_argument("--run", type=int, choices=VARIANTS)
    group.add_argument("--prepare", action="store_true")
    args = ap.parse_args()
    if args.prepare:
        for key in MODELS:
            prepare(args.directory, key, args.perl, args.bng)
    elif args.run:
        run(args.directory, args.root, args.run)
    else:
        records = []
        for key in MODELS:
            pair = [json.loads((args.root/f"{key}_{v}.json").read_text()) for v in VARIANTS]
            check(pair)
            records.append(pair)
        args.output.write_text(json.dumps(dict(path="10G", records=records), indent=2, allow_nan=False)+"\n")
