"""Compare an integrated W7 lane or --array against the Python linear scan and C tree."""
import argparse
import io
from sim import HERE, run, tool
from gen_model import package
from bngnet import Network, Reaction
from ssa_model.lane_a import LaneConfig, CompiledModel
from ssa_model.lane_b import LaneB, MAX_COUNT
from ssa_model.xoroshiro import stream_states


def program(f, lane, seed, repair=False, expect_overflow=False, first=0, auto=False):
    def write(addr, value):
        print(f"0 {addr:x} {value:x}", file=f)

    def read(addr, value, op=1):
        print(f"{op} {addr:x} {value:x}", file=f)

    def load(addr, index, data, length=2):
        for i in range(length):
            write(16+i, (data >> (32*i)) & 0xffffffff)
        write(addr, index)

    def pair(addr, value):
        read(addr, value & 0xffffffff)
        read(addr+1, value >> 32)

    read(0, 0x55B30101)
    load(2, lane.ft+lane.frac, lane.end)
    for k, (a, b) in enumerate(stream_states(seed, first+64, first)):
        load(3, k, a | b << 64, 4)
    for i, v in enumerate(lane.initial):
        write(16, v)
        for k in range(64):
            write(4, (k << 9) | i)
    words = list(lane.descriptor_words())
    for j in range(len(lane.channels)):
        for a in range(4):
            write(16+a, words[4*j+a])
        write(6, j)
    ranges = []
    edge = 0
    for i in range(len(lane.initial)):
        begin = edge
        for j, r in enumerate(lane.channels):
            if (i, 0) in r.factors:
                write(13, edge | j << 14)
                edge += 1
        ranges.append(begin | edge << 15)
        if auto:
            load(15, i, ranges[-1])
    upper = [min(MAX_COUNT, v+(v+9)//10) for v in lane.initial]
    old = {}

    def start(lo, hi):
        def change(addr, index, value):
            if old.get((addr, index)) != value:
                load(addr, index, value)
                old[addr, index] = value

        for i, v in enumerate(hi):
            change(5, i, lo[i] | (v << 24))
        tree = [0]*8192
        for j, r in enumerate(lane.channels):
            tree[4096+j] = r.propensity(hi)
            change(7, j, tree[4096+j])
        for p in range(4095, 0, -1):
            tree[p] = tree[2*p] + tree[2*p+1]
            # Only ancestors of existing leaves can ever be visited.
            if (p << (13-p.bit_length())) < 4096+len(lane.channels):
                change(8, p, tree[2*p])
        load(1, 0, tree[1])

    def pause(lo, hi, dirty, t):
        read(1, 0, 2)
        pair(5, sum(1 << k for k in dirty))
        pair(7, sum(1 << k for k, v in enumerate(t) if v == lane.end))
        for i in sorted({i for row in dirty.values() for i in row}):
            # Check the reduction against a separate read of each live slot.
            write(9, i)
            for k, v in enumerate(t):
                if v < lane.end:
                    read(64+k, 0, 3)
            write(10, i)
            read(1, 0, 2)
            read(10, 0, 4)
            read(11, 0, 5)
            if repair:
                load(5, i, lo[i] | hi[i] << 24)
                upper[i] = hi[i]
                write(12, ranges[i])
                read(1, 0, 2)
                pair(12, sum(r.propensity(upper) for r in lane.channels))
        if repair:
            write(14, 0)
        else:
            start(lo, hi)

    start([v-v//10 for v in lane.initial], [min(MAX_COUNT, v+(v+9)//10) for v in lane.initial])
    if expect_overflow:
        read(1, 0, 2)
        load(5, 0, 2 << 24)
        write(12, ranges[0])
        read(1, 4, 2)
        return
    trace, final = lane.reference(64, seed, deferred=True, on_pause=None if auto else pause, first=first)
    result = lane.run(seed=seed, trace=True, deferred=True, first=first)
    assert result["trace"] == trace and result["final"] == final
    read(1, 2, 2)
    if auto:
        read(20, result["update_barriers"])
        read(21, sum(n for _, _, n in result["repair_origins"]))
        read(22, result["updates"])
    write(10, 0)
    read(1, 2, 2)
    read(10, MAX_COUNT)
    read(11, 0)
    read(2, result["pl_cycles"])
    read(3, len(trace))
    read(4, sum(row[3] for row in trace))
    for i in range(len(lane.initial)):
        write(9, i)
        for k, row in enumerate(final):
            read(64+k, row[i])
    print(len(trace), "candidates,", result["update_barriers"], "pauses")


def array_program(f, model, active, five):
    # Replay separate seed streams against one broadcast model. Hold the
    # other lanes stopped at their first barrier while each lane finishes.
    jobs = []
    for lane in range(active):
        buf = io.StringIO()
        program(buf, model, 73, repair=True, first=64*lane, auto=five == "auto")
        rows = [(int(op), int(addr, 16), int(data, 16))
                for op, addr, data in (line.split() for line in buf.getvalue().splitlines())]
        start = rows.index((0, 1, 0))
        # Split after the job reset and the last slot seed command.
        begin = rows.index((0, 2, model.ft+model.frac))+1
        end = rows.index((0, 3, 63))+1
        jobs.append((rows[begin:end], rows[end:start], rows[start+1:]))

    def page(index, rows):
        for op, addr, value in rows:
            print(f"{op} {index*4096+addr:x} {value:x}", file=f)

    image = {None: 0x55B40401, "private": 0x55B50501, "shared": 0x55B50502, "auto": 0x55B60501}[five]
    for i in range(5 if five else 4):
        page(i, [(1, 0, image)])
    page(7, [(1, 0, 0)])
    page(15, rows[1:begin])
    for i, (seeds, shared, _) in enumerate(jobs):
        assert shared == jobs[0][1]
        page(i, seeds)
    page(15, jobs[0][1])
    mask = (1 << active)-1
    packed = sum(1 << ((6 if five else 8)*i) for i in range(active))
    page(15, [(0, 1, mask | (256 if five == "auto" else 0)), (1, 1, packed)])
    for i, (_, _, checks) in enumerate(jobs):
        page(i, checks)
    page(15, [(1, 1, 2*packed)])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--array", action="store_true")
    ap.add_argument("--five", choices=("private", "shared", "auto"))
    args = ap.parse_args()
    array = args.array or bool(args.five)
    build = HERE / (f"build/w7_five_{args.five}" if args.five else
                    "build/w7_array_sim" if array else "build/w7_sim")
    build.mkdir(parents=True, exist_ok=True)
    model = CompiledModel.from_net_file(HERE.parent / "stage0/models/vilar_oscillator.net")
    (build / "lane_model_pkg.sv").write_text(package(model, LaneConfig(count_bits=17), 50., 64, 16, 16))
    with (build / "program.txt").open("w") as f:
        vectors(f, array, args.five)
    simulate(build, array, args.five)


def vectors(f, array, five):
    def rx(lhs, rhs, c):
        return Reaction(lhs, rhs, c, c, str(c))

    reactions = [rx({0:2, 1:2}, {2:1, 3:1}, .03), rx({2:1, 3:1}, {0:2, 1:2}, .3),
                 rx({}, {2:1}, 1.5)]
    model = LaneB.compile(Network("four", list("abcd"), [6, 4, 3, 2], reactions, {}), 2.)
    if array:
        for active in ((5, 1, 4, 2, 3) if five else (4, 1, 3, 2)):
            array_program(f, model, active, five)
    else:
        for repair in (False, True):
            program(f, model, 73, repair)
        # Pack many consecutive leaves under common parents, including
        # zero-to-positive transitions and both sides of the root.
        many = [rx({0:1}, {1:1}, .03125)]*9 + [rx({}, {}, 0.)]*2040 + [rx({1:1}, {0:1}, .25)]
        program(f, LaneB.compile(Network("overlap", ["a", "b"], [8, 0], many, {}), 1.), 29, True)
        overflow = [rx({}, {0:1}, 2.**23), rx({0:1}, {}, 3.*2**21)]
        program(f, LaneB.compile(Network("overflow", ["x"], [0], overflow, {}), 1e-6), 29,
                repair=True, expect_overflow=True)
        for r in [rx({0:4}, {}, 1.), rx({}, {0:1}, 2.**-20), rx({}, {0:1}, 2.**23-.5)]:
            program(f, LaneB.compile(Network("one", ["x"], [1], [r], {}),
                                     1. if r.c < 2 else 1e-6, frac=41), 43)


def simulate(build, array, five):
    rtl = ["ssa_common", "lane_b_counts", "lane_b_rate", "lane_b_select", "lane_b_service", "lane_b"]
    if array:
        rtl.append("lane_b_array")
    defs = ["-d", "W7_ARRAY"] if array else []
    if five:
        defs += ["-d", "W7_FIVE"]
        if five == "shared":
            defs += ["-d", "W7_SHARED"]
        if five == "auto":
            defs += ["-d", "W7_AUTO"]
    run([tool("xvlog"), "-sv", *defs,
         "lane_model_pkg.sv", *(str(HERE / f"rtl/{s}.sv") for s in rtl),
         str(HERE / "tb/tb_lane_b.sv")], build)
    run([tool("xelab"), "-O3", "tb_lane_b", "-s", "w7"], build)
    out = run([tool("xsim"), "w7", "--runall"], build)
    if "PASS integrated lane" not in out:
        raise SystemExit(out[-2000:])
    print(next(line for line in out.splitlines() if "PASS integrated lane" in line))


if __name__ == "__main__":
    main()
