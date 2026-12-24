"""Compare DDR FPGA execution, including cold replay, to deferred C and Python."""
import argparse
from sim import HERE, run, tool
from gen_model import package
from bngnet import Network, Reaction
from ssa_model.lane_a import LaneConfig, CompiledModel
from ssa_model.lane_b import LaneB
from ssa_model.xoroshiro import stream_states


def descriptor(r):
    delta = dict(r.changes)
    addr = sorted(set(delta) | {i for i, _ in r.factors})
    data = r.mantissa << 96 | (r.shift & 255) << 120
    for i, a in enumerate(addr):
        data |= a << (11*i) | (delta.get(a, 0) & 255) << (44+8*i)
    for i in range(4):
        field, dec = (addr.index(r.factors[i][0]), r.factors[i][1]) if i < len(r.factors) else (4, 0)
        data |= field << (76+3*i) | dec << (88+2*i)
    return data


def generate(f, slots, seed, auto=False, hp=False, pipe=False, resident=False, wide=False, long_rows=False, paired_case=None, compact=False):
    def rx(a, b, c):
        return Reaction(a, b, c, c, str(c))

    a, b, c, d = 0, 511, 1025, 2047
    reactions = [rx({a: 2, b: 2}, {c: 1, d: 1}, .05), rx({b: 1}, {a: 1}, .25),
                 rx({d: 1}, {a: 2}, 1.), rx({a: 1}, {}, .08),
                 rx({c: 1}, {b: 2}, .75), rx({a: 1, b: 1}, {d: 1}, .003),
                 rx({a: 1}, {b: 1}, .5), rx({b: 1}, {}, .05), rx({}, {d: 1}, 4.)]
    if auto:
        # Put the cold channel and the last dependency at the capacity limits.
        reactions[-1] = rx({a: 1}, {d: 1}, 0. if resident else 1.)
    flat = [0, 4096, 8192, 12288, 16384, 20480, 24576, 28672, 32767]
    # Exercise a sibling pair, a middle level and both ends of the cache.
    leaves = [0, 4095, 0, 1, 0, 257, 0, 2048, 0]
    if pipe:
        flat[-1] = 61439 if wide else 40959
    if hp:
        leaves[-1] = 4095  # last leaf of the last 64-entry group
    if compact:
        # Compact addressing recovers the leaf relative to each page base.
        flat[7] = flat[6]+leaves[7]
    if paired_case == "odd_start":
        flat[-1] -= 1  # odd page base, last reaction in the 33rd aligned pair
    if paired_case == "even_group":
        leaves[-1] -= 64  # final partial page ends with an even group
    x = [0]*2048
    x[a], x[b], x[c], x[d] = 6, 8, 3, 2
    lane = LaneB.compile(Network("ddr", list(map(str, range(len(x)))), x, reactions, {}), 2.)
    pauses = []
    def stopped(lo, hi, dirty, t):
        pauses.append((lo.copy(), hi.copy(), dirty.copy(), t.copy()))
    trace, final = lane.reference(slots, seed, deferred=True, on_pause=stopped)
    ref = lane.run(slots, seed, deferred=True)
    assert final == ref["final"] and len(trace) == ref["candidates"] and len(pauses) == ref["update_barriers"]

    def op(reg, value, code=0):
        print(f"{code} {reg:x} {value:x}", file=f)
    def load(reg, index, value, words=2):
        for i in range(words):
            op(16+i, (value >> (32*i)) & 0xffffffff)
        op(reg, index)

    lo = [v-v//10 for v in x]
    hi = [v+(v+9)//10 for v in x]
    masses = [r.propensity(hi) for r in lane.channels]
    load(1, slots | ((lane.ft+lane.frac) << 8), lane.end)
    for k, (s, t) in enumerate(stream_states(seed, slots)):
        load(2, k, s | (t << 64), 4)
        for i in (a,b,c,d):
            load(3, (k << 11) | i, x[i], 1)
    for i in (a,b,c,d):
        load(4, i, lo[i] | (hi[i] << 24))
    totals = [sum(masses[j:j+2]) for j in range(0,len(masses),2)]
    for node in range(1,128):
        half = 64 >> (node.bit_length()-1)
        start = (node*2*half) - 128
        load(5, node, sum(totals[start:start+half]))
    nodes = {}
    for j, r in enumerate(lane.channels):
        payload = descriptor(r) | masses[j] << 128
        bnk = j//2
        if bnk == 4:
            for i in range(6):
                op(i, (payload >> (32*i)) & 0xffffffff, 3)
            break
        bank = 4 if pipe and bnk==0 else bnk
        op(9, bank << 8 | 128 | bnk)
        pos = 4096 + leaves[j]
        while pos > 1:
            key = (bank << 12) | (pos >> 1)
            nodes[key] = nodes.get(key, 0) + (0 if pos & 1 else masses[j])
            pos >>= 1
        load(7, bank << 12 | leaves[j], payload, 6)
    for key, value in nodes.items():
        load(6, key, value)
    if auto:
        # Zero-rate dependencies leave the reference trajectory unchanged.
        # Cross several CSR line boundaries with alternating paired and
        # scattered reads, including a wrap of every response FIFO.
        extra = [32000+4*k+i for k in range(27) for i in (0,1,3)] if long_rows else []
        if long_rows:
            # The scanner can queue local tokens while the first spill
            # waits for a return, independently of the seven read credits.
            extra[2:2] = range(100, 136)
        edge = (245760-12 if wide else 163840-12 if pipe else 131072)-sum(len(dict(r.factors)) for r in lane.channels)
        edge -= 4*len(extra)
        for i in (a,b,c,d):
            first = edge
            for index in extra:
                op(23, (edge & 65535) | (index << 16))
                edge += 1
            for j,r in enumerate(lane.channels):
                if i in dict(r.factors):
                    op(23, ((edge & 65535) | (flat[j] << 16)) if pipe else edge | (flat[j] << 17))
                    edge += 1
            load(22, i, first | (edge<<18))
        for index in extra:
            # True third-order escapes are interleaved with local tokens.
            factors = sum((8192+i) << (14*k) for k,i in enumerate((a,b,c)))
            load(24, index, factors if compact and index>=32000 else 0, 6)
        for j,r in enumerate(lane.channels):
            factors = sum((i | (dec<<11) | 8192) << (k*14) for k,(i,dec) in enumerate(r.factors))
            key = (j//2)<<12 | leaves[j]
            coeff = r.mantissa | ((r.shift & 255)<<24)
            load(24, flat[j], factors | (coeff<<56) | (key<<88) | (masses[j]<<128), 6)
    if hp:
        if compact:
            for page in range(4):
                op(30, (page << 16) | flat[2*page])
        op(30, (4 << 16) | (flat[-1]-leaves[-1]))
        for g in range(64):
            load(31, 4*64+g, masses[-1] if g==leaves[-1]//64 else 0)
        for j in range(flat[-1]-63,flat[-1]):
            load(27, j, 0, 6)
        if paired_case == "odd_start":
            # A nonzero predecessor must never win in the first aligned pair.
            load(27, flat[-1]-64, masses[-1] << 128, 6)
        op(0, 0, 4)  # issue the accumulated commands as HP0 bursts
    load(10, 0, sum(masses))
    for lo, hi, dirty, t in ([] if auto else pauses):
        done = sum(1 << k for k,v in enumerate(t) if v == lane.end)
        op(1, done << 16 | next(iter(dirty)) << 4, 2)
        op(2, sum(1 << k for k in dirty), 1)
        for i in sorted({i for row in dirty.values() for i in row}):
            load(4, i, lo[i] | (hi[i] << 24))
        for j,r in enumerate(lane.channels):
            v = r.propensity(hi)
            if v != masses[j]:
                load(8, (j//2) << 12 | leaves[j], (v << 64) | ((v-masses[j]) % 2**64), 4)
                masses[j] = v
        load(10, 0, sum(masses))
    op(1, ((1 << slots)-1) << 16 | 2, 2)
    if auto:
        op(5, len(pauses), 1)
        op(6, sum(v for _,_,v in ref["repair_origins"]), 1)
        op(7, ref["updates"] + len(extra)*sum(v for _,_,v in ref["repair_origins"]), 1)
        if hp:
            op(128, ref["selected"][-1], 1)
            op(260, ref["selected"][-1], 1)
        if pauses and not hp:
            for j,r in enumerate(lane.channels):
                mass = r.propensity(pauses[-1][1])
                op(25,flat[j])
                op(26,mass & 0xffffffff,1)
                op(27,mass >> 32,1)
    op(3, ref["candidates"], 1)
    op(4, ref["events"], 1)
    for j in range(4):
        op(136 if pipe and j==0 else 8+j, sum(ref["selected"][2*j:2*j+2]), 1)
    for i in (a,b,c,d):
        op(13, i)
        for k,row in enumerate(final):
            op(32+k, row[i], 1)
    print(slots, "slots", len(trace), "proposals", len(pauses), "pauses")


def activity(build, path, horizon, window, compact, guard, ext, sparse, bounds, overlap, parallel, thin=False, addressed=False, restore=False, rapid=False, slots=16):
    """Use the native firmware to produce the same HP0 commands and MIG layout as hardware."""
    import shutil
    import struct
    import subprocess
    import sys
    sys.path.insert(0, str(HERE.parent))
    from ssafpga import config, Model, images, ddr

    variant = images.W7_DDR_PARALLEL if parallel else images.W7_DDR_OVERLAP if overlap else images.W7_DDR_SPARSE if sparse else images.W7_DDR_EXT if ext else images.W7_DDR_GUARD if guard else images.W7_DDR_COMPACT if compact else images.W7_DDR_WINDOW if window else images.W7_DDR_II2
    if thin:
        variant = images.W7_DDR_RAPID if rapid else images.W7_DDR_RESTORE if restore else images.W7_DDR_OFFSET if addressed else images.W7_DDR_THIN
        from ssafpga import w7_thinning
        from study.w7_volume_board import case
        model, duration, laws, _ = case(path, HERE.parent/"stage3/build/mixed")
        if addressed:
            from ssafpga import w7_envelope
            plan = w7_envelope.compile_model(model,horizon or duration,laws,bounds=bounds,
                                             variant=variant,cache=False,steps=1).base
        else:
            plan = w7_thinning.compile_model(model, horizon or duration, laws, bounds=bounds)
        program = plan.program
        cmd = plan.command(73,slots)
        ref = plan.reference(73,slots)
    else:
        program = ddr.compile_model(Model.load(path), horizon, variant=variant, bounds=bounds)
        cmd = program.command(73, slots, program.pins[:5])
        ref = program.lane.run(slots, 73, deferred=True, repair_profile=overlap)
    env = config.tool_env()
    gcc = shutil.which("gcc", path=env["PATH"])
    flags = "PROPOSALS DDR_AUTO DDR_HP MIG PIPE FLOW WIDE PREFETCH PAIR QUAD BURST II2".split()
    if window:
        flags.append("WINDOW")
    if compact:
        flags.append("COMPACT")
    if guard:
        flags.append("GUARD")
    if ext:
        flags.append("EXT")
    if sparse:
        flags.append("SPARSE")
    if overlap:
        flags.append("OVERLAP")
    if parallel:
        flags.append("PARALLEL")
    if thin:
        flags.extend(["VOLUME", "INCREMENTAL", "THIN"])
    if addressed:
        flags.extend(["ENVELOPE","GROUPS","COMPILED","RESIDENT","OFFSET"])
    if restore:
        flags.append("RESTORE")
    if rapid:
        flags.append("RAPID")
    fw = build/"activity.exe"
    subprocess.run([gcc, "-O2", "-std=c11", "-DW7_ACTIVITY", *("-DSSA_W7_"+s for s in flags),
                    str(HERE.parent/"stage3/arm/test_ddr.c"), "-o", str(fw)], env=env, check=True)
    data = b"".join(struct.pack(f"<{len(c)+1}I", len(c), *c) for c in (*program.chunks(), cmd))
    raw = subprocess.run([str(fw)], input=data, stdout=subprocess.PIPE, env=env, check=True).stdout
    count, total = struct.unpack_from("<IQ", raw)
    offset = 12 + 8*count
    if len(raw) != offset + 64512*32 or count%16:
        raise RuntimeError("unexpected firmware output")
    with (build/"activity.txt").open("w") as f:
        print(count, f"{total:x}", file=f)
        for width, start, end in ((8, 12, offset), (32, offset, len(raw))):
            for pos in range(start, end, width):
                print(raw[pos:pos+width][::-1].hex(), file=f)
        print(f'1 3 {ref["candidates"]:x}\n1 4 {ref["events"]:x}', file=f)
        if sparse:
            scans = sum(v for _, _, v in ref["repair_origins"])
            print(f'1 5 {ref["update_barriers"]:x}\n1 6 {scans:x}\n1 7 {ref["updates"]:x}', file=f)
        if parallel:
            for reg, key in ((156, "zero_products"), (157, "zero_patches")):
                print(f"1 {reg:x} {ref[key]:x}", file=f)
        if overlap:
            start = 0
            for b, size in enumerate(program.sizes):
                for base, key in ((512, "evaluated"), (640, "patched")):
                    expected = sum(ref[key][start:start+size])
                    print(f"1 {base+b:x} {expected:x}", file=f)
                start += size
        for i in range(len(program.lane.initial)):
            print(f"0 d {i:x}", file=f)
            for k, row in enumerate(ref["final"]):
                print(f"1 {32+k:x} {row[i]:x}", file=f)
    print(variant, path, "ticket", program.ticket, "events", ref["events"], "HP0 commands", count)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--auto",action="store_true")
    parser.add_argument("--hp", action="store_true")
    parser.add_argument("--mig", action="store_true")
    parser.add_argument("--pipe", action="store_true")
    parser.add_argument("--flow", action="store_true")
    parser.add_argument("--wide", action="store_true")
    parser.add_argument("--quad", action="store_true")
    parser.add_argument("--burst", action="store_true")
    parser.add_argument("--ii2", action="store_true")
    parser.add_argument("--activity-slots",type=int,choices=range(1,17),default=16,
                        help="number of active trajectory slots for a firmware replay")
    parser.add_argument("--rapid", action="store_true", help="v40 proposal forwarding and early repair reads")
    parser.add_argument("--restore", action="store_true", help="v39 incremental state restoration")
    parser.add_argument("--offset", action="store_true", help="v38 addressed PL DRAM updates")
    parser.add_argument("--thin", action="store_true", help="--activity selects a volume case name")
    parser.add_argument("--parallel", action="store_true")
    parser.add_argument("--overlap", action="store_true")
    parser.add_argument("--sparse", action="store_true")
    parser.add_argument("--bounds", choices=("auto", "sparse", "legacy"), default="auto")
    parser.add_argument("--ext", action="store_true")
    parser.add_argument("--guard", action="store_true")
    parser.add_argument("--compact", action="store_true")
    parser.add_argument("--window", action="store_true")
    parser.add_argument("--activity", help="capture a staged run on a .net model to W7 SAIF")
    parser.add_argument("--horizon", type=float, default=.02)
    parser.add_argument("--pair", action="store_true")
    parser.add_argument("--prefetch", action="store_true")
    parser.add_argument("--no-saif", action="store_true", help="check the firmware replay without logging activity")
    args = parser.parse_args()
    if args.activity_slots!=16 and not args.activity:
        parser.error("--activity-slots requires --activity")
    if args.no_saif and not args.activity:
        parser.error("--no-saif requires --activity")
    # Each generation retains the preceding generation's features.
    releases = ("auto", "hp", "mig", "pipe", "flow", "wide", "prefetch", "pair", "quad", "burst", "ii2", "window", "compact", "guard", "ext", "sparse", "overlap", "parallel", "thin", "offset", "restore", "rapid")
    enabled = [name for name in releases if getattr(args, name)]
    suffix = ""
    if enabled:
        suffix = "_" + enabled[-1]
        for name in releases[:releases.index(enabled[-1])+1]:
            setattr(args, name, True)
    hp, auto = args.hp, args.auto
    if args.bounds != "auto" and not args.sparse:
        parser.error("--bounds requires --sparse")
    if args.sparse:
        suffix += "_" + args.bounds
    if args.ext and not args.activity:
        parser.error("--ext requires --activity MODEL for a firmware-generated extended command stream")
    if args.activity:
        if not args.ii2:
            parser.error("--activity requires --ii2, --window, --compact or --guard")
        suffix += "_replay" if args.no_saif else "_activity"
    build = HERE / f"build/w7_ddr{suffix}_sim"
    build.mkdir(parents=True, exist_ok=True)
    model = CompiledModel.from_net_file(HERE.parent / "stage0/models/vilar_oscillator.net")
    (build / "lane_model_pkg.sv").write_text(package(model, LaneConfig(count_bits=17), 50., 64, 16, 16))
    with (build / "program.txt").open("w") as f:
        for slots in (16, 5, 1):
            generate(f, slots, 73, auto, hp, args.pipe, compact=args.compact, wide=args.wide)
        if args.flow:
            for slots in (16, 13, 3):
                generate(f, slots, 89, auto, hp, args.pipe, compact=args.compact, resident=True, wide=args.wide)
        if args.pair:
            for case in ("odd_start", "even_group"):
                generate(f, 5, 89, auto, hp, args.pipe, compact=args.compact, wide=True, paired_case=case)
        if args.prefetch:
            # Corrupt a repair line with later reads outstanding. A fresh
            # launch must start with both response queues empty.
            print(f"5 {33792+32000//2+3:x} 0", file=f)
            generate(f, 5, 79, auto, hp, args.pipe, compact=args.compact, wide=True, long_rows=True)
            print("5 0 0", file=f)
            generate(f, 5, 79, auto, hp, args.pipe, compact=args.compact, wide=True, long_rows=True)
        if args.mig:
            for line in ((30719, 46078) if args.compact else (30719, 46078, 64511) if args.wide else (20479, 30718) if args.pipe else (16383, 24575)):
                print(f"5 {line:x} 0", file=f)
                generate(f, 16, 73, auto, hp, args.pipe, compact=args.compact, wide=args.wide)
    rtl = ["ssa_common", "lane_b_counts", "lane_b_select", "lane_b_rate", "lane_b", "lane_b_ddr_repair", "lane_b_ddr_hp", "lane_b_ddr"]
    if args.thin:
        rtl.append("lane_b_thinning")
    defines = [item for name in releases if getattr(args, name)
               for item in ("-d", f"DDR_{name.upper()}")]
    sources = [str(HERE.parent/"stage3/rtl/ssa_mig_bridge.sv")] if args.mig else []
    sources += ["lane_model_pkg.sv", *(str(HERE/f"rtl/{s}.sv") for s in rtl),
                str(HERE/"tb/tb_lane_b_ddr.sv")]
    if args.pair:
        sources.append(str(HERE/"tb/tb_lane_b_ddr_pair.sv"))
    if args.offset:
        run([tool("xvlog"), "-sv", str(HERE/"rtl/lane_b_ddr_hp.sv"), str(HERE/"tb/tb_w7_offset.sv")],build)
        run([tool("xelab"), "-O3", "tb_w7_offset", "-s", "offset"],build)
        out = run([tool("xsim"), "offset", "--runall"],build)
        if "PASS addressed descriptor" not in out or "Fatal:" in out or "ERROR:" in out:
            raise SystemExit(out[-2000:])
        print(next(line for line in out.splitlines() if "PASS addressed descriptor" in line))
    if args.activity:
        activity(build, args.activity, args.horizon, args.window, args.compact, args.guard, args.ext, args.sparse, args.bounds, args.overlap, args.parallel, args.thin, args.offset, args.restore, args.rapid, args.activity_slots)
        run([tool("xvlog"), "-sv", *defines, "-d", "DDR_ACTIVITY", *sources], build)
        run([tool("xelab"), "-O3", "-debug", "typical", "tb_lane_b_ddr", "-s", "activity"], build)
        (build/"trace.tcl").write_text("run all\n"*3 + "quit\n" if args.no_saif else """run all
open_saif w7.saif
log_saif [get_objects -r /tb_lane_b_ddr/dut/*]
run all
close_saif
run all
quit
""")
        out = run([tool("xsim"), "activity", "-tclbatch", "trace.tcl"], build)
        if "PASS W7 ACTIVITY" not in out or "Fatal:" in out or "ERROR:" in out:
            raise SystemExit(out[-2000:])
        print(*(line for line in out.splitlines() if "W7 ACTIVITY" in line or "W7 block totals" in line), sep="\n")
        if args.no_saif:
            raise SystemExit(0)
        # The RTL dump includes every bit of unpacked RAMs (over 1 GB).
        # Only propagate signals with at most one index into the netlist.
        with (build/"w7.saif").open("rb") as raw, (build/"scalar.saif").open("wb") as out:
            for line in raw:
                if b"\\]\\[" not in line:
                    out.write(line)
        raise SystemExit(0)
    run([tool("xvlog"), "-sv", *defines, *sources], build)
    if args.pair:
        run([tool("xelab"), "-O3", "tb_lane_b_ddr_pair", "-s", "boundaries"], build)
        out = run([tool("xsim"), "boundaries", "--runall"], build)
        if "PASS paired selector boundaries" not in out or "Fatal:" in out:
            raise SystemExit(out[-2000:])
        print(next(line for line in out.splitlines() if "PASS paired selector boundaries" in line))
    run([tool("xelab"), "-O3", "tb_lane_b_ddr", "-s", "ddr"], build)
    out = run([tool("xsim"), "ddr", "--runall"], build)
    if "PASS DDR proposal" not in out or "Fatal:" in out:
        raise SystemExit(out[-2000:])
    print(next(line for line in out.splitlines() if "PASS DDR proposal" in line))
    if args.prefetch:
        print(next(line for line in out.splitlines() if "Peak repair tokens" in line))
