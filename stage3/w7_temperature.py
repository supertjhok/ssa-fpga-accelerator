"""Read PL DDR calibration status or recalibrate an idle W7 v15 or v16 image over 10G."""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from ssafpga import ddr, net


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--recalibrate", action="store_true",
                        help="reset PL DRAM and restore its tables on the next job")
    args = parser.parse_args()
    link = net.Link()
    try:
        print(json.dumps(ddr.temperature(link, recalibrate=args.recalibrate), indent=2))
    finally:
        link.close()


if __name__ == "__main__":
    main()
