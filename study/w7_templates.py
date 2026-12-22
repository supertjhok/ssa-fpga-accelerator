"""Count exact W7 repair templates in runtime models. No board access.

The proposed on-chip table holds the most frequent factor/coefficient
records plus an escape to the original record. Compare with 63-bit inline
records that can encode any order <= 2. Mutable mass stays per reaction.
Counts describe static coverage, independent of the frequency of repairs.
"""
import argparse
from collections import Counter
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from ssafpga import Model, ddr, images
from study.run_netstat import resolve


def inline_record(channel, block):
    """Encode two species IDs, order or escape, coefficient and block ID."""
    if len(channel.factors) > 2:
        return 3
    ids = sum(i << (2 + 11*k) for k, (i, _) in enumerate(channel.factors))
    coefficient = channel.mantissa | ((channel.shift & 255) << 24)
    return len(channel.factors) | ids | (coefficient << 24) | (block << 56)


def decode_record(word, index, starts):
    """Rebuild the factor offsets, coefficient and 19-bit repair key."""
    order = word & 3
    if order == 3:
        return None  # read the existing DDR record at index
    first = (word >> 2) & 2047
    second = (word >> 13) & 2047
    factors = ((first, 0), (second, int(second == first)))[:order]
    block = word >> 56
    key = (block << 12) | (index - starts[block])
    exponent = (word >> 48) & 255
    return factors, (word >> 24) & 0xffffff, (exponent ^ 128) - 128, key


def check_inline(program):
    starts = []
    hits = []
    for block, size in enumerate(program.sizes):
        starts.append(len(hits))
        for offset in range(size):
            index = len(hits)
            r = program.lane.channels[index]
            word = inline_record(r, block)
            expected = (r.factors, r.mantissa, r.shift, (block << 12) | offset)
            decoded = decode_record(word, index, starts)
            if word.bit_length() > 63 or decoded != (expected if len(r.factors) <= 2 else None):
                raise ValueError(f"bad inline repair record at {index}")
            hits.append(decoded is not None)
    return hits


def coverage(channels, bits=12):
    # Four 14-bit factors and the compiled 24+8 bit coefficient. Keep
    # offsets, factor order and zero-rate records exactly as encoded.
    keys = Counter((r.factors, r.mantissa, r.shift) for r in channels)
    hits = sum(count for _, count in keys.most_common((1 << bits)-1))
    return len(channels), len(keys), hits


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("models", nargs="+", help="network paths or benchmark names")
    parser.add_argument("--bits", type=int, choices=range(1, 17), default=12)
    parser.add_argument("--T", type=float, default=.1)
    args = parser.parse_args()
    print("model scope records unique dictionary_hits inline_hits")
    for name in args.models:
        model = Model.load(Path(name) if Path(name).is_file() else resolve(name))
        program = ddr.compile_model(model, args.T, variant=images.W7_DDR_WINDOW)
        channels = program.lane.channels
        hits = check_inline(program)
        for scope, start in (("all", 0), ("spill", 24576)):
            if start < len(channels):
                print(Path(name).stem, scope, *coverage(channels[start:], args.bits), sum(hits[start:]))
