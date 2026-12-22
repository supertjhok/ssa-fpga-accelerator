"""Measure one resident v18 or v19 release, or compare two saved 10G runs."""
import argparse
from pathlib import Path
from statistics import median
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from study.w7_wide_compare import match, read, stats

MODELS = "stage3/build/w7_memory_cases"
# Each process gets its own host cache. Keep the order identical across images.
CASES = {
    "bcr": "--repeats 12",
    "supervisor": "--supervisor --repeats 8",
    "session": "--session --repeats 8",
    "none": "--pin-count 0 --repeats 6",
    "one": "--pin-count 1 --repeats 8",
    "two": "--pin-count 2 --repeats 8",
    "egfr": "--model egfr_net --T .1 --slots 8 --capacity 256 --repeats 6",
    "multi": "--model multisite2 --T 1 --slots 8 --capacity 64 --repeats 6",
    "five": f"--model {MODELS}/five.net --T .5 --fixed --repeats 8",
    "four": f"--model {MODELS}/five.net --T .5 --pin-count 4 --repeats 8",
    "repair": f"--model {MODELS}/repair.net --fixed --repeats 8",
    "mixed": f"--model {MODELS}/mixed.net --T .05 --fixed --repeats 12",
    "decay40": f"--model {MODELS}/decay40.net --T .02 --fixed --repeats 12",
    "repair60": f"--model {MODELS}/repair60.net --T .02 --fixed --repeats 12",
    "stride60": f"--model {MODELS}/stride60.net --T .04 --fixed --repeats 12",
    "decay60": f"--model {MODELS}/decay60.net --T .02 --fixed --repeats 12",
    "supervisor60": f"--model {MODELS}/decay60.net --T .02 --supervisor --repeat-mfk --repeats 8",
    "session60": f"--model {MODELS}/decay60.net --T .02 --session --repeats 8",
}


def measure(folder, version):
    from stage3.w7_memory_cases import generate
    generate(ROOT/MODELS)
    folder.mkdir(exist_ok=True, parents=True)
    flag = {18: "--wide", 19: "--prefetch"}[version]
    cases = CASES.copy()
    if version == 19:
        cases["host60"] = cases["supervisor60"].replace("--repeat-mfk", "")
    for name, options in cases.items():
        target = folder/f"w7_prefetch_{version}_{name}.json"
        print(target.name, flush=True)
        subprocess.run([sys.executable, "-u", "stage3/bench_w7_ddr.py", flag,
                        *options.split(), "--output", str(target)], cwd=ROOT, check=True)


def checked_pair(folder, name):
    a, b = [read(folder, v, name, series="prefetch") for v in (18, 19)]
    match(a, b)
    for i, (x, y) in enumerate(zip(a["trials"], b["trials"], strict=True)):
        old, new = (x["dram"][0], y["dram"][0]) if b["supervisor"] else (x, y)
        for field in ("metadata_reads", "early_searches", "overlap_rounds", "edge_reads"):
            if old[field] != new[field]:
                raise ValueError(f"{name} trial {i} differs on {field}")
        if name == "repair60" and y["misses"]:
            raise ValueError("repair-only control had cold selections")
        if name == "stride60" and new["metadata_reads"] != y["scans"]*18432:
            raise ValueError("expected every scan to touch every external pair")
        if name in ("decay40", "decay60", "mixed", "repair60", "stride60"):
            if new["peak_metadata_reads"] < 2 or not new["mixed_reads"]:
                raise ValueError(f"{name} did not overlap external reads")
    return a, b


def compare(folder):
    print("All pairs show v18 / v19.\n")
    print("| Workload | Repeats | Repair ms | FPGA ms | Staged M/s | First s | Repeat ms |")
    print("|---|---:|---:|---:|---:|---:|---:|")
    def metrics(d):
        repair = 1000*median(r["repair_s"] for r in d["trials"][1:])
        return (f"{repair:.3f}", *stats(d))
    for name in CASES:
        a, b = checked_pair(folder, name)
        cells = [f"{x} / {y}" for x, y in zip(metrics(a), metrics(b))]
        print("|", name, "|", len(b["trials"])-1, "|", " | ".join(cells), "|")
    control = read(folder, 19, "supervisor60", "prefetch")
    host = read(folder, 19, "host60", "prefetch")
    match(control, host)
    if any(r["event_hint_source"] != ("MFK" if i == 0 else "W7 log")
           for i, r in enumerate(host["trials"])):
        raise ValueError("expected a fresh estimate followed by measured event counts")
    print(f"\nv19 supervisor60 with measured counts: {stats(host)[-1]} ms on repeat")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", nargs="?", type=Path, default=ROOT/"study/results")
    parser.add_argument("--measure", type=int, choices=(18, 19), help="run on the selected resident release")
    args = parser.parse_args()
    if args.measure:
        measure(args.folder.resolve(), args.measure)
    else:
        compare(args.folder)
