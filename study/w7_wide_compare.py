"""Check the paired W7 v17/v18 10G results and print a Markdown timing table."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
from statistics import median

NAMES = ("bcr", "supervisor", "session", "two", "one", "none", "multi", "egfr",
         "five", "four", "repair", "decay40", "decay60")
SETTINGS = ("model", "T", "slots", "seed", "capacity", "supervisor", "session",
            "fixed", "pin_count", "metering")
WORK = ("events", "hits", "misses", "pins", "barriers", "updates", "scans", "descriptor_reads")
DIRECT = ("candidates", "checked", "selections", "edge_reads")


def read(folder, version, name, series="wide"):
    path = folder / f"w7_{series}_{version}_{name}.json"
    data = json.loads(path.read_text())
    variant = {17: "flow", 18: "wide", 19: "prefetch", 20: "pair", 21: "quad", 22: "burst", 23: "ii2", 24: "window", 25: "compact", 26: "guard"}[version]
    if data["transport"] != "10G UDP" or data["image"] != f"img_w7_ddr_{variant}_net":
        raise ValueError(f"{path} has the wrong transport or release")
    if len(data["trials"]) < 2:
        raise ValueError(f"{path} has no repeats")
    for i, row in enumerate(data["trials"]):
        if row["descriptor_reads"] != row["misses"]:
            raise ValueError(f"{path} trial {i} has inconsistent descriptor traffic")
        if data["supervisor"]:
            if row["programmed"] or row["image_id"] != {17: 0x55BD0101, 18: 0x55BE0101, 19: 0x55BF0101, 20: 0x55C00101, 21: 0x55C10101, 22: 0x55C20101, 23: 0x55C30101, 24: 0x55C40101, 25: 0x55C50101, 26: 0x55C60101}[version]:
                raise ValueError(f"{path} trial {i} did not use the resident release")
        elif not row["checked"] or bool(row["upload"]) != (i == 0):
            raise ValueError(f"{path} trial {i} requires C validation and first-trial upload only")
    return data


def match(a, b):
    for field in SETTINGS:
        if a[field] != b[field]:
            raise ValueError(f"{a['model']} settings differ on {field}")
    fields = WORK if a["supervisor"] else WORK + DIRECT
    for i, (x, y) in enumerate(zip(a["trials"], b["trials"], strict=True)):
        for field in fields:
            if x[field] != y[field]:
                raise ValueError(f"{a['model']} trial {i} differs on {field}")


def stats(data):
    rows = data["trials"][1:]
    def seconds(key):
        return median(row[key] for row in rows)
    staged = "-" if data["supervisor"] else f"{rows[0]['events']/1e6/seconds('wall_s'):.3f}"
    return (f"{seconds('run_s')*1000:.3f}", staged,
            f"{data['trials'][0]['end_to_end_s']:.3f}", f"{seconds('end_to_end_s')*1000:.2f}")


def compare(folder):
    print("All pairs show v17 / v18.\n")
    print("| Workload | Repeats | FPGA ms | Staged M/s | First s | Repeat ms |")
    print("|---|---:|---:|---:|---:|---:|")
    for name in NAMES:
        b = read(folder, 18, name)
        previous = ("-",)*4
        if name != "decay60":
            a = read(folder, 17, name)
            match(a, b)
            previous = stats(a)
        cells = [f"{x} / {y}" for x, y in zip(previous, stats(b))]
        print("|", name, "|", len(b["trials"])-1, "|", " | ".join(cells), "|")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", nargs="?", type=Path, default=Path(__file__).parent/"results")
    compare(parser.parse_args().folder)
