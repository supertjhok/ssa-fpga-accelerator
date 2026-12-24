"""Compare v33 thinning, v34 one interval and v34 adaptive over 10G."""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from ssafpga import ddr, images, net
from study.w7_boundary import BASE, summarize
from study.w7_volume_board import CASES, check, measure

MODES = {"v33":images.W7_DDR_THIN, "single":images.W7_DDR_ENVELOPE,
         "adaptive":images.W7_DDR_ENVELOPE}
ORDERS = ("forward","reverse")


def run(args):
    modes = ["v33"] if args.run==33 else ["single","adaptive"]
    cases = CASES
    if args.order=="reverse":
        modes = modes[::-1]
        cases = cases[::-1]
    folder = args.root/args.order
    folder.mkdir(parents=True, exist_ok=True)
    link = net.Link()
    try:
        for name in cases:
            for mode in modes:
                path = folder/f"{mode}_{name}.json"
                if path.exists():
                    raise FileExistsError(path)
                print(name,mode,flush=True)
                row = measure(link,name,args.directory,None,MODES[mode],steps=1 if mode=="single" else None)
                check(row)
                path.write_text(json.dumps(row,allow_nan=False))
                print("verified",name,mode,row.get("chosen",1),row["events"],
                      *(round(row[k],5) for k in ("compile_s","device_s","load_s","total_s")),
                      flush=True)
    finally:
        link.close()


def audit(records):
    refs = {(r["model"],r["windows"]):r for r in json.loads(BASE.read_text())["records"]}
    results = {}
    for name in CASES:
        results[name] = {}
        for mode in MODES:
            pair = [records[o][mode][name] for o in ORDERS]
            for row in pair:
                check(row)
                if row["model"] != name or row["windows"] is not None:
                    raise ValueError("wrong experiment")
                if mode=="v33":
                    continue
                if row["requested"] != (1 if mode=="single" else None):
                    raise ValueError("wrong mode")
                steps = row["chosen"]
                if steps not in (1,2,4,8,16) or (mode=="single" and steps!=1):
                    raise ValueError("invalid interval count")
                expected = [1] + [steps]*(len(row["calls"])-1)
                if ([c["intervals"] for c in row["calls"]] != expected or
                        row["interval_checks"] != sum(expected)):
                    raise ValueError("missing interval replay")
            result = summarize(pair,refs)
            result.update(steps=pair[0].get("chosen",1),
                          candidates=sum(c["candidates"] for c in pair[0]["calls"]))
            if result["steps"] != pair[1].get("chosen",1):
                raise ValueError("non-reproducible selection")
            results[name][mode] = result
        for order in ORDERS:
            a,b = (records[order][m][name] for m in ("adaptive","single"))
            if a["ticket"] != b["ticket"] or a["first_sha256"] != b["first_sha256"]:
                raise ValueError("control mismatch")
            if a["chosen"]==1 and a["final_sha256"] != b["final_sha256"]:
                raise ValueError("single-interval mismatch")
    return results


def sensitivity(args):
    """Repeat the small difference on EGFR and probe the ST interval count."""
    path = args.root/"sensitivity.json"
    if path.exists():
        raise FileExistsError(path)
    series = []
    link = net.Link()
    try:
        for name,counts in (("egfr_net",(1,2,2,1)),("ST",(8,16))):
            for steps in counts:
                row = measure(link,name,args.directory,None,MODES["adaptive"],steps=steps)
                check(row)
                print(name,steps,row["total_s"],row["device_s"],row["load_s"],flush=True)
                series.append(row)
    finally:
        link.close()
    path.write_text(json.dumps(series,allow_nan=False))


def collect(args):
    records = {o:{m:{n:json.loads((args.root/o/f"{m}_{n}.json").read_text()) for n in CASES}
                  for m in MODES} for o in ORDERS}
    summary = audit(records)
    for name,rows in summary.items():
        for mode,r in rows.items():
            print(name,mode,r["steps"],r["candidates"],r["events"],
                  *(round(r[k],5) for k in ("total_s","compile_s","load_s","device_s")),
                  round(r["events_s"]/1e6,5),[round(z,3) for z in r["z"]])
    controls = json.loads((args.root/"sensitivity.json").read_text())
    for row in controls:
        # Count every verified interval in the first group of a forced run.
        row["checked_boundaries"] = row["calls"][0]["intervals"]
        check(row)
    args.output.write_text(json.dumps(dict(path="10G",summary=summary,records=records,sensitivity=controls),
                                      allow_nan=False,indent=2)+"\n")


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--run",type=int,choices=(33,34))
    mode.add_argument("--sensitivity",action="store_true")
    ap.add_argument("--order",choices=ORDERS,default="forward")
    ap.add_argument("--root",type=Path,default=Path("stage3/build/envelope"))
    ap.add_argument("--directory",type=Path,default=Path("stage3/build/mixed"))
    ap.add_argument("--output",type=Path,default=BASE.with_name("w7_envelope_board.json"))
    args = ap.parse_args()
    (run if args.run else sensitivity if args.sensitivity else collect)(args)
