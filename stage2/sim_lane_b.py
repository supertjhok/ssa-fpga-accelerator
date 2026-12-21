"""Check the Design B rate pipeline, inverse CDF and count banks in XSIM."""
import bisect
from itertools import accumulate
import random
from sim import HERE, run, tool
from gen_model import package
from ssa_model.lane_a import LaneConfig, CompiledModel
from ssa_model.lane_b import Channel, MAX_COUNT


def vectors():
    rng = random.Random(73)
    for shift in (-120, -119, -64, -24, -1, 0, 1, 40, 63):
        for count in (0, 1, 2, 3, 4, MAX_COUNT):
            for order in range(5):
                yield [count]*4, tuple((0,i) for i in range(order)), MAX_COUNT, shift
    for _ in range(12000):
        counts = [rng.randrange(1 << rng.randint(1,24)) for _ in range(4)]
        indices = sorted(rng.choices(range(4), k=rng.randrange(5)))
        factors = tuple((s, indices[:a].count(s)) for a,s in enumerate(indices))
        yield counts, factors, rng.randrange(1<<24), rng.randint(-120,63)


def check_tree():
    build = HERE / "build/w7_tree_sim"
    build.mkdir(parents=True, exist_ok=True)
    rng = random.Random(73)
    tests = writes = patches = 0
    # Sparse 3,749-channel geometry, followed by sparse updates and
    # a degenerate distribution with one nonzero leaf at the right edge.
    weights = [rng.randrange(1 << 51) if j % 5 else 0 for j in range(3749)] + [0]*347
    old = {}
    with (build / "tree_vectors.txt").open("w") as f:
        for phase in range(3):
            if phase == 1:
                weights[132] = 0
                weights[275] = 1 << 63
            if phase == 2:
                weights = [0]*4095 + [(1 << 64)-1]
            tree = [0]*4096 + weights
            for node in range(4095, 0, -1):
                left = tree[2*node]
                tree[node] = left + tree[2*node+1]
                if old.get(node) != left:
                    print(f"1 {node:x} {left:x}", file=f)
                    writes += 1
                    old[node] = left
            sums = list(accumulate(weights))
            for t in [0, sums[-1]-1, *sums[:-1], *(rng.randrange(sums[-1]) for _ in range(4096))]:
                if t < sums[-1]:
                    print(f"0 {bisect.bisect_right(sums,t):x} {t:x}", file=f)
                    tests += 1
        # Two range updates without a tree reload. Empty the right edge
        # first, then exercise every left path and both delta signs.
        for indices in (range(4095, -1, -1), rng.sample(range(4096), 4096)):
            for j in indices:
                v = rng.randrange(1 << 50)
                delta = (v - weights[j]) % (1 << 64)
                print(f"2 {j:x} {delta:x}", file=f)
                weights[j] = v
                patches += 1
            sums = list(accumulate(weights))
            for j, prefix in enumerate(sums):
                print(f"0 {j:x} {prefix-1:x}", file=f)
                tests += 1
    run([tool("xvlog"), "-sv", str(HERE / "rtl/lane_b_select.sv"), str(HERE / "tb/tb_lane_b_select.sv")], build)
    run([tool("xelab"), "-O3", "tb_lane_b_select", "-s", "w7_tree"], build)
    out = run([tool("xsim"), "w7_tree", "--runall"], build)
    message = f"PASS lane_b_select checked {tests} targets and {writes} writes and {patches} patches"
    if message not in out:
        raise SystemExit(out[-2000:])
    print(message)


def main():
    build = HERE / "build/w7_rate_sim"
    build.mkdir(parents=True, exist_ok=True)
    cfg = LaneConfig(count_bits=17)
    model = CompiledModel.from_net_file(HERE.parent / "stage0/models/vilar_oscillator.net")
    (build / "lane_model_pkg.sv").write_text(package(model, cfg, 50., 64, 16, 16))
    with (build / "rate_vectors.txt").open("w") as f:
        total = errors = 0
        for x, factors, c, s in vectors():
            chan = Channel(c, s, factors, ())
            counts = sum((x[factors[i][0]] if i < len(factors) else 1) << (24*i) for i in range(4))
            offsets = sum(d << (2*i) for i, (_,d) in enumerate(factors))
            try:
                expected, error = chan.propensity(x), 0
            except OverflowError:
                expected, error = 0, 1
            if total % 17 == 0:
                print("0 0 0 0 0 0 0", file=f)
            print(f"1 {counts:x} {offsets:x} {c:x} {s & 255:x} {expected:x} {error}", file=f)
            total += 1
            errors += error
    run([tool("xvlog"), "-sv", "lane_model_pkg.sv", str(HERE / "rtl/ssa_common.sv"),
         str(HERE / "rtl/lane_b_rate.sv"), str(HERE / "tb/tb_lane_b_rate.sv")], build)
    run([tool("xelab"), "-O3", "tb_lane_b_rate", "-s", "w7_rate"], build)
    out = run([tool("xsim"), "w7_rate", "--runall"], build)
    if f"PASS lane_b_rate checked {total} valid vectors" not in out:
        raise SystemExit(out[-2000:])
    print(f"PASS {total} vectors including {errors} range errors")
    check_tree()
    for pipe in (0, 1):
        defs = ["-d", "W7_FIVE"] if pipe else []
        run([tool("xvlog"), "-sv", *defs, str(HERE / "rtl/lane_b_counts.sv"),
             str(HERE / "tb/tb_lane_b_counts.sv")], build)
        name = f"w7_counts_{pipe}"
        run([tool("xelab"), "-O3", "tb_lane_b_counts", "-s", name], build)
        out = run([tool("xsim"), name, "--runall"], build)
        expected = f"PASS lane_b_counts latency={5+2*pipe}"
        if expected not in out:
            raise SystemExit(out[-2000:])
        print(next(line for line in out.splitlines() if expected in line))


if __name__ == "__main__":
    main()
