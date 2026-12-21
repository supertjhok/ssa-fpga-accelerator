"""Trace-based upper bound on hits if static reaction descriptors move to PL DDR."""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from study.run_netstat import resolve
from ssafpga import Model
from ssa_model.lane_b import LaneB


def locality(selected, pilot, proposal_rate):
    # A 512-bit native MIG read supplies four consecutive 16-byte
    # descriptors. Rank blocks using only pilot data. The full-trace
    # ranking provides an optimistic bound for this fixed layout.
    def blocks(values):
        return [sum(values[i:i+4]) for i in range(0, len(values), 4)]

    lines = blocks(selected)
    sample = blocks(pilot)
    order = sorted(range(len(lines)), key=sample.__getitem__, reverse=True)
    best = sorted(lines, reverse=True)
    total = sum(lines)
    if not total:
        return []
    rows = []
    for kib in (0, 1, 4, 8, 16, 32):
        misses = total - sum(lines[i] for i in order[:kib*16])
        rows.append(dict(pinned_KiB=kib, best_hit_fraction=sum(best[:kib*16])/total,
                         pilot_hit_fraction=1-misses/total, reads=misses,
                         GB_s_per_lane=64 * proposal_rate * misses / total / 1e9))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("board", type=Path)
    args = parser.parse_args()
    board = json.loads(args.board.read_text())
    nw = Model.load(resolve(board["model"])).network
    lane = LaneB.compile(nw, board["T"])
    pilot_T, pilot_seed = board["T"]/100, (board["seed"]+1) % 2**64
    pilot = LaneB.compile(nw, pilot_T).run(seed=pilot_seed, deferred=True)
    ref = lane.run(seed=board["seed"], deferred=True)
    rate = board["runs"][0]["pl_candidates_s"]
    for row in board["runs"]:
        if row["candidates"] != sum(ref["selected"]) or row["cycles"] != ref["pl_cycles"]:
            raise ValueError(f"reference differs from hardware: {ref['pl_cycles']} vs {row['cycles']} cycles")
    print(json.dumps(dict(model=board["model"], proposals_s=rate,
                          pilot_T=pilot_T, pilot_seed=pilot_seed, pilot_candidates=pilot["candidates"],
                          descriptors=locality(ref["selected"], pilot["selected"], rate)), indent=2))


if __name__ == "__main__":
    main()
