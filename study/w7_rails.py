"""Independent W7 rail pass, with 10G jobs and matched 12 V input samples.

Use the existing AMP pwrmon1 logger only on builds whose core 0 ELF ends
below 0x01000000. Only logger start/stop and ring retrieval use XSDB.
"""
import argparse
import json
import os
from pathlib import Path
from statistics import mean, median
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT/"stage3")]
from ssafpga import ddr, net
from study.w7_pair import SERIES, audit_window, energy_cases, release, staged
import pwr


def summarize(row, samples, modes, hz):
    audit_window(row)
    lo, hi = row["ticks"]
    # The two telemetry markers bracket the host window. They each
    # cost one 10G request, outside the GPP interval.
    if abs((hi-lo)/hz - row["board_window_s"]) > .01:
        raise ValueError("rail markers disagree with host time")
    w = pwr.window(samples, modes, lo, hi)
    if (w["records"] < 50 or w["bad_records"] or
            abs(w["records"] - (hi-lo)/hz/.020) > 2):
        raise ValueError(f"insufficient coverage: {w}")
    return w


def measure(version, port, series):
    from net_power import PowerLog, RB
    if not RB.ELF1.is_file():
        raise FileNotFoundError(RB.ELF1)
    variant = release(version)
    link = net.Link()
    log = PowerLog(period_us=20000)
    def mark():
        return ddr.submit(link, [ddr.THERMAL, 0, 0, 0]).start_ticks
    try:
        ddr.require_idle(link, variant)
        log.start()
        try:
            data = staged(link, variant, port, series, mark=mark)
        finally:
            records, modes, ctl = log.stop()
        ddr.require_idle(link, variant)
    finally:
        link.close()
    if (ctl["status"] != pwr.ST_DONE or ctl["err"] or ctl["sweeps_failed"] or
            not 0 < len(records) == ctl["seq"] < ctl["ring_n"] or
            any(r[1] != i for i, r in enumerate(records))):
        raise ValueError(f"invalid logger status {ctl}")
    for case in data.values():
        for row in case.get("trials", [case]):
            row["board_meter"] = ",".join(x for x in row["board_meter"].split(",") if not x.startswith("SN:"))
            a, b = row["ticks"]
            trace = [r for r in records if a <= r[0] < b]
            row["rails"] = summarize(row, trace, modes, ctl["timer_hz"])
            row["raw"] = trace
    return dict(image=variant, transport="10G UDP", control=ctl, staged=data)


def compare(folder, series="window"):
    for v in SERIES[series]:
        report = json.loads((folder/f"w7_{series}_{v}_rails.json").read_text())
        if report["image"] != release(v) or report["transport"] != "10G UDP":
            raise ValueError("unexpected image or link")
        ctl = report["control"]
        data = report["staged"]
        main = json.loads((folder/f"w7_{series}_{v}_energy.json").read_text())["staged"]
        for case in data.values():
            for r in case.get("trials", [case]):
                if summarize(r, r["raw"], ctl["scan_mode"], ctl["timer_hz"]) != r["rails"]:
                    raise ValueError("rail trace mismatch")
        def watts(r):
            return r["rails"]["VCCINT"]["w"], r["rails"]["total_w"], r["board_W"]
        idle = [watts(data[k]) for k in ("idle", "idle_after")]
        print(v, "W VCCINT / five rails / DC idle before and after", *idle)
        base = [mean(pair) for pair in zip(*idle)]
        for name in energy_cases(series):
            case = data[name]
            rows = case["trials"]
            if (len(rows) != 3 or any(case[k] != main[name][k] for k in ("ticket","jobs","pins","T","seed")) or
                    any(r[k] != s[k] for r, s in zip(rows, main[name]["trials"], strict=True)
                        for k in ("board_events","updates","checked","misses"))):
                raise ValueError(f"work mismatch: {name}")
            def energy(i, ref=0):
                return median((watts(r)[i]-ref)*r["board_window_s"]*1e6/r["board_events"] for r in rows)
            print(v, name, "W", *(f"{median(watts(r)[i] for r in rows):.4f}" for i in range(3)),
                  "gross/delta uJ", *(f"{energy(i):.4f}/{energy(i,base[i]):.4f}" for i in range(3)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", nargs="?", type=Path, default=ROOT/"study/results")
    parser.add_argument("--series", choices=("window", "compact", "guard"), default="window")
    parser.add_argument("--measure", type=int, choices=(23,24,25,26))
    parser.add_argument("--board-meter", default="auto")
    args = parser.parse_args()
    if args.measure:
        if args.measure not in SERIES[args.series]:
            parser.error("wrong version for series")
        with tempfile.TemporaryDirectory() as tmp:
            os.environ["SSA_MODEL_CACHE"] = tmp
            result = measure(args.measure, args.board_meter, args.series)
        (args.folder/f"w7_{args.series}_{args.measure}_rails.json").write_text(json.dumps(result, allow_nan=False)+"\n")
    else:
        compare(args.folder, args.series)
