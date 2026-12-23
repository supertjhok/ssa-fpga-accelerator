"""Cold layout and warm 10G checks. Use separate empty folders per planner."""
import argparse
import json
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from study.w7_activity_board import ALL, RELEASES, SEEDS, live, measure, previous_winners, summarize
from ssafpga import net, supervise as S, w7

EXTRA_SEEDS = tuple(range(9011, 9027))

# Separate identical network payloads at different horizons to require a fresh upload.
GROUPS = {
    28: ("fceri_gamma2", "fceri_trimer", "ligand10", "fceri_ji", "fceri_lyn_745",
         "fceri_fyn_archive", "fceri_fyn_lig", "gen_Barua2009", "gen_JakSimple",
         "gen_Barua2013", "fceri_ji_long", "fceri_lyn_745_long", "fceri_fyn_archive_long",
         "fceri_fyn_lig_long", "fceri_gamma2_long"),
    27: ("BCR", "egfr_net"),
}


def run(folder, directory, release, names, *, seeds=SEEDS):
    group = GROUPS[release]
    if any(n not in group for n in names) or len(set(names)) != len(names):
        raise ValueError("unknown or repeated input for this image")
    folder.mkdir(parents=True, exist_ok=True)
    os.environ["SSA_MODEL_CACHE"] = str(folder.resolve()/"cache")
    variant = RELEASES[release][0]
    if live() != variant:
        start = perf_counter()
        link = net.Link()
        try:
            w7.activate(link, variant=variant)
        finally:
            link.close()
        print("switched to", variant, perf_counter()-start, flush=True)
    winners = previous_winners()
    with TemporaryDirectory() as tmp:
        S.LOG = Path(tmp)/"run.jsonl"
        for name in names or group:
            dest = folder/(name+".json")
            if dest.exists():
                raise ValueError(f"already recorded {dest}")
            record = measure(name, directory, capture_layout=True, seeds=seeds)
            record.update(summarize(record, winners, seeds=seeds))
            if record["initial"] != variant or record["selected"] != variant:
                raise ValueError(f"unexpected image on {name}")
            dest.write_text(json.dumps(record, indent=2)+"\n")
            print("layout", name, record["layout"], flush=True)


def compare(name, before, after, winners, *, seeds=SEEDS):
    """Audit matched live runs without assuming matching reaction order."""
    for row in (before, after):
        if row["model"] != name or any(row[k] != value for k, value in summarize(row, winners, seeds=seeds).items()):
            raise ValueError(f"inconsistent timings for {name}")
        if (row["selected"] != row["initial"] or row["selected"] != winners.get(name, row["initial"])
                or row["first"]["cache"] != "miss" or row["first"]["upload_s"] <= 0
                or row["first"]["warm_tables"] or row["fresh"]["cache"] != "hit"
                or row["layout"]["pilot"]["wall_s"] != row["layout_pilot_s"]
                or not 0 < row["layout_pilot_s"] <= row["layout"]["plan_s"] <= row["first_total_s"]
                or sum(row["layout"]["sizes"]) != row["reactions"]):
            raise ValueError(f"expected a cold layout and preloaded image for {name}")
    if any(before[k] != after[k] for k in ("T", "species", "reactions", "selected", "stopping")):
        raise ValueError(f"unmatched workloads for {name}")
    prefix = after["layout"]["pilot"]["prefix"]
    if not (0 < prefix["steps"] <= prefix["limit"] and
            0 < prefix["evaluations"] <= prefix["evaluation_limit"] and
            0 < prefix["through"] <= prefix["horizon"] == after["T"]):
        raise ValueError(f"invalid prefix for {name}")
    same = before["layout"]["ticket"] == after["layout"]["ticket"]
    if same:
        for a, b in zip(before["warm"], after["warm"], strict=True):
            if any(a[k] != b[k] for k in ("events", "candidates")):
                raise ValueError(f"counts changed with identical layout for {name}")
    return dict(model=name, same_ticket=same,
                first_speedup=before["first_total_s"]/after["first_total_s"],
                first_rate_ratio=after["first_events_s"]/before["first_events_s"],
                warm_rate_ratio=after["warm_events_s"]/before["warm_events_s"],
                before=before, after=after)


def report(before, after, output, controls=None):
    winners = previous_winners()

    def pair(name, folders, seeds=SEEDS):
        rows = [json.loads((folder/(name+".json")).read_text()) for folder in folders]
        return compare(name, *rows, winners, seeds=seeds)

    data = dict(path="10G", trajectories=16, baseline="d12d0a1",
                records=[pair(name, (before, after)) for name in ALL])
    if controls:
        # The first case in each group absorbs any immediate post-load recalibration.
        data["controls"] = [pair(name, controls) for name in ("fceri_trimer", "fceri_gamma2", "egfr_net", "BCR")]
        data["warm_check"] = pair("fceri_fyn_archive", controls, EXTRA_SEEDS)
    output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--directory", type=Path, default=Path("stage3/build/mixed"))
    ap.add_argument("--report", type=Path, metavar="AFTER", help="compare folders offline")
    ap.add_argument("--extra-seeds", action="store_true", help="use 16 independent warm seeds")
    ap.add_argument("--controls", nargs=2, type=Path, metavar=("OLD", "NEW"),
                    help="optional folders for post-load calibration checks")
    ap.add_argument("--output", type=Path, default=Path("study/results/w7_layout_board.json"))
    ap.add_argument("folder", type=Path)
    ap.add_argument("release", type=int, choices=GROUPS, nargs="?")
    ap.add_argument("names", nargs="*")
    args = ap.parse_args()
    if args.report is not None and args.release is None:
        report(args.folder, args.report, args.output, args.controls)
    elif args.release is not None and args.report is None and args.controls is None:
        run(args.folder, args.directory, args.release, args.names, seeds=EXTRA_SEEDS if args.extra_seeds else SEEDS)
    else:
        ap.error("choose a release for board runs or --report AFTER for offline analysis")
