import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from ssa_model import xoroshiro as X  # noqa: E402


def test_matrix_powers_match_stepping():
    s = X.seed_state(12345)
    for k in range(0, 9):
        v = s
        for _ in range(1 << k):
            _, a, b = X.step(*v)
            v = (a, b)
        assert X.jump(*s, log2_steps=k) == v, k


def test_jump_matches_vigna_constants():
    for seed in (1, 2, 0xDEADBEEF):
        s = X.seed_state(seed)
        assert X.jump(*s) == X.jump_vigna(*s)


def test_streams_differ_and_are_nonzero():
    st = X.stream_states(7, 8)
    assert len(set(st)) == 8
    assert all(a | b for a, b in st)


def test_output_is_roughly_uniform():
    r = X.Stream(*X.seed_state(3))
    n = 20000
    ones = sum(bin(r.next64()).count("1") for _ in range(n))
    # 64 n bits, each 1 with probability 1/2: mean 32 n, sd 4 sqrt(n)
    assert abs(ones - 32 * n) < 5 * 4 * n ** 0.5


def test_stream_state_direct_matches_sequential():
    seq = X.stream_states(11, 300)
    for i in (0, 1, 2, 7, 64, 255, 299):
        assert X.stream_state(11, i) == seq[i]
    assert X.stream_states(11, 300, 250) == seq[250:]
