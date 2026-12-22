"""Write deterministic synthetic .net inputs for the two W7 memory stress tests.

Generate before starting the file-to-result timer. Both images must see
the same files. The five-bank case uses four banks on v15.
"""
import argparse
import json
from pathlib import Path
import sys


def generate(folder):
    folder.mkdir(exist_ok=True, parents=True)
    for name, species, channels in (
        # Every change of the bound touches one long contiguous CSR row.
        ("repair", ["1 A 20000"], ("1 0 0.002" for _ in range(16384))),
        # Equal-weight blocks, 20% cold with four banks, all hot with five.
        ("five", [f"{j+1} A{j} 100000" for j in range(128)],
         (f"0 {j%128+1} 10" for j in range(20480))),
    ):
        with (folder/f"{name}.net").open("w", encoding="ascii") as stream:
            print("begin species", *species, "end species", "begin reactions", sep="\n", file=stream)
            for index, channel in enumerate(channels, 1):
                print(index, channel, file=stream)
            print("end reactions", file=stream)


def verify(folder):
    """Check changes in residency and stream state without re-uploading."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from ssafpga import Model, ddr, images, net
    from stage3.run_w7_ddr import validate
    from study.run_netstat import resolve

    variant = images.W7_DDR_PIPE
    link = net.Link()
    try:
        ddr.require_idle(link, variant)
        report = dict(image=variant, transport="10G UDP", cases=[])
        for path, horizon in [(resolve("BCR"), .1), (folder/"repair.net", .1), (folder/"five.net", .5)]:
            p = ddr.compile_model(Model.load(path), horizon, variant=variant)
            case = dict(model=path.stem, T=horizon, slots=16, ticket=p.ticket,
                        upload=ddr.upload(link, p), runs=[])
            for seed in (73, 79, 89):
                reference = p.lane.run(16, seed, deferred=True)
                for pins in (p.pins[:4], p.pins, p.pins[:1], p.pins[:2], []):
                    row, counts = ddr.run(link, p, seed, 16, pins)
                    validate(row, counts, reference, p.sizes)
                    case["runs"].append(dict(seed=seed, **row))
                print("PASS", path.stem, seed, "five consecutive launches", flush=True)
            report["cases"].append(case)
        ddr.require_idle(link, variant)
        return report
    finally:
        link.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", type=Path, metavar="JSON",
                        help="also stress the resident v16 board over 10G and save validated runs")
    args = parser.parse_args()
    folder = Path(__file__).resolve().parent/"build"/"w7_memory_cases"
    generate(folder)
    if args.verify:
        args.verify.write_text(json.dumps(verify(folder), indent=2, allow_nan=False)+"\n")
