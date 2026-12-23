"""Validate and summarize raw v26, v27 and unbatched v27 session traces."""

from pathlib import Path
import argparse
import json
import math
from statistics import median
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from ssafpga.gpp import Reading, integrate
from stage3 import pwr


def summarize(d):
    log = d["logger"]
    records, modes, ctl = log["records"], log["modes"], log["ctl"]
    if (
        ctl["status"] != pwr.ST_DONE
        or ctl["err"]
        or ctl["sweeps_failed"]
        or not 0 < len(records) == ctl["seq"] < ctl["ring_n"]
        or any(rec[1] != i for i, rec in enumerate(records))
    ):
        raise ValueError("incomplete logger ring")
    for w in d["windows"]:
        samples = [Reading(*r) for r in w["trace_s_V_A_W"]]
        dc = integrate(samples, 0.0, w["board_window_s"], w["board_events"])
        if not math.isclose(dc["board_gross_J"], w["board_gross_J"], rel_tol=1e-8):
            raise ValueError("unreproducible DC integral")
        if pwr.window(records, modes, *w["ticks"]) != w["rail"]:
            raise ValueError("unreproducible rail window")
    rows = [w for w in d["windows"] if w["calls"]]
    if len(rows) < 3 or [r["rep"] for r in rows] != list(range(len(rows))):
        raise ValueError("incomplete windows")
    idle = [w for w in d["windows"] if not w["calls"]]
    if len(idle) != 2:
        raise ValueError("missing idle bracket")
    idle_dc = sum(w["board_W"] for w in idle) / 2
    idle_core = sum(w["rail"]["VCCINT"]["w"] for w in idle) / 2
    values = []
    for w in rows:
        calls = w["calls"]
        events = sum(c["events"] for c in calls)
        if events != w["board_events"] or w["board_coarse"] or w["rail"]["bad_records"]:
            raise ValueError("invalid energy denominator or logging")
        info = [c["info"] for c in calls]
        if any(i["image_id"] != d["image"]["image_id"] or i["streams"] != d["n"] for i in info):
            raise ValueError("image or ensemble changed")
        dt = w["board_window_s"]
        rail_t = (w["ticks"][1] - w["ticks"][0]) / d["logger"]["ctl"]["timer_hz"]
        if abs(rail_t - dt) > 0.01:
            raise ValueError("misaligned clocks")
        if not math.isclose(w["core_nJ"], w["rail"]["VCCINT"]["w"] * rail_t * 1e9 / events):
            raise ValueError("invalid core energy")
        run = sum(i["run_s"] for i in info)

        def avg(key):
            return sum(i[key] for i in info) / len(info)

        values.append(
            dict(
                events=events,
                calls=len(info),
                M_s=events / dt / 1e6,
                PL_M_s=events / run / 1e6,
                seconds=dt / len(info),
                other_s=(dt - run) / len(info),
                requests=avg("requests"),
                udp=avg("datagrams"),
                payload_B=4 * avg("result_words"),
                dc_nJ=w["board_gross_J"] * 1e9 / events,
                core_nJ=w["core_nJ"],
                dc_W=w["board_W"],
                core_W=w["rail"]["VCCINT"]["w"],
                marginal_dc_nJ=(w["board_gross_J"] - idle_dc * dt) * 1e9 / events,
                marginal_core_nJ=w["core_nJ"] - idle_core * rail_t * 1e9 / events,
                acceptance=events / sum(i["candidates"] for i in info),
                misses=avg("misses"),
                retries=avg("retries"),
                recalibrations=avg("recalibrations"),
            )
        )
    total = sum(v["events"] for v in values)
    elapsed = sum(v["seconds"] * v["calls"] for v in values)
    pooled = dict(
        M_s=total / elapsed / 1e6,
        seconds=elapsed / sum(v["calls"] for v in values),
        core_nJ=sum(v["core_nJ"] * v["events"] for v in values) / total,
        dc_nJ=sum(v["dc_nJ"] * v["events"] for v in values) / total,
        recalibrations=sum(v["recalibrations"] * v["calls"] for v in values),
    )
    return dict(
        median={key: median(v[key] for v in values) for key in values[0]},
        windows=values,
        pooled=pooled,
        first_s=d["file_to_json_s"],
        idle_W=[idle_dc, idle_core],
        T=d["T"],
        n=d["n"],
        image=d["image"],
        sha256=d["sha256"],
        batching=d["batching"],
    )


def compare(left, right):
    if any(left[k] != right[k] for k in ("model", "sha256", "n", "T")):
        raise ValueError("unmatched experiments")

    def signatures(d):
        return {
            c["seed"]: (c["events"], c["moments_hash"])
            for c in [d["first"]] + [c for w in d["windows"] for c in w["calls"]]
        }

    a, b = signatures(left), signatures(right)
    common = set(a) & set(b)
    if len(common) <= 1 or any(a[k] != b[k] for k in common):
        raise ValueError("missing or unequal matched samples")
    return len(common)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folders", type=Path, nargs="+")
    p.add_argument("--output", type=Path)
    args = p.parse_args()
    reference, report = {}, {}
    for folder in args.folders:
        group = report[folder.name] = {}
        for path in sorted(folder.glob("*.json")):
            d = json.loads(path.read_text())
            if path.stem.startswith("dispatch_"):
                trials = d["trials"]
                group[path.stem] = dict(
                    chosen=d["chosen"],
                    predicted=d["predicted"],
                    n=d["n"],
                    seconds={
                        label: median(t["seconds"] for t in trials if t["label"] == label)
                        for label in d["predicted"]
                    },
                )
                continue
            if "windows" not in d:
                continue
            name = d["model"]
            key = (name, d["T"], d["n"])
            result = group[name] = summarize(d)
            if key in reference:
                result["matched"] = compare(reference[key], d)
            else:
                reference[key] = d
            print(
                folder.name,
                name,
                "first",
                round(result["first_s"], 4),
                {k: round(v, 5) for k, v in result["median"].items()},
            )
    if args.output:
        args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
