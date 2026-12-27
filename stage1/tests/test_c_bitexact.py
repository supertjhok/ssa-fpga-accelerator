"""The C copy (stage1/c/lane_a.c) must reproduce the Python specification exactly: same events, same
final time (integer), same statistics and same final state, trajectory by trajectory."""
import os
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))
from ssa_model.lane_a import CompiledModel, LaneConfig, export_text, run_ensemble  # noqa: E402

ROOT = HERE.parent
EXE = Path(os.environ.get("SSA_LANE_EXE") or HERE / "c" / "lane_a.exe")
MINGW = Path(os.environ.get("SSA_MINGW_BIN", r"C:\msys64\mingw64\bin"))
CASES = [
    (ROOT / "third_party/converted/tests/birth_death.net", 20.0, 12),
    (ROOT / "third_party/converted/tests/dimerisation.net", 5.0, 40),
    (ROOT / "third_party/converted/tests/two_stage.net", 5.0, 12),
    (ROOT / "third_party/converted/tests/telegraph.net", 5.0, 40),
    (ROOT / "third_party/converted/tests/isomerisation.net", 2.0, 20),
    (ROOT / "third_party/catalyst_models/multistate.net", 0.5, 6),
]


@pytest.mark.skipif(not EXE.exists(), reason="build stage1/c/lane_a.exe first")
@pytest.mark.parametrize("w,hm,wsel,wtau", [(48, 0, 0, 0), (24, 8, 20, 16)])
@pytest.mark.parametrize("net,T,n", CASES, ids=[c[0].stem for c in CASES])
def test_c_matches_python(tmp_path, net, T, n, w, hm, wsel, wtau):
    cfg = LaneConfig(W=w, Hm=hm, Wsel=wsel, Wtau=wtau)
    m = CompiledModel.from_net_file(net)
    f = tmp_path / "model.txt"
    f.write_text(export_text(m, cfg, T))
    first, seed = 3, 99
    env = dict(os.environ, PATH=str(MINGW) + os.pathsep + os.environ.get("PATH", ""))
    out = subprocess.run([str(EXE), str(f), str(seed), str(first), str(n), "traj", "1"], capture_output=True,
                         text=True, check=True, env=env).stdout.split("\n")
    finals, stats = run_ensemble(m, cfg, T, n, seed=seed, first=first)
    for i in range(n):
        st = stats[i]
        want = [first + i, st.events, st.t_final, st.stalls, st.truncated_to_zero, st.negative,
                st.count_overflow, int(st.absorbed), st.gap_exceeded, *finals[i]]
        got = [int(v) for v in out[i].split()]
        assert got == want, f"trajectory {first + i}"
    if w == 24 and "multistate" in str(net):
        assert sum(st.gap_exceeded for st in stats) > 0   # the guard does fire at a narrow W


SEQ_CASES = [
    (ROOT / "third_party/converted/tests/dimerisation.net", 5.0),
    (ROOT / "third_party/converted/tests/telegraph.net", 5.0),
    (HERE / "tests/models/decay.net", 5.0),        # A -> 0 from 8: most trajectories end absorbed
]


@pytest.mark.skipif(not EXE.exists(), reason="build stage1/c/lane_a.exe first")
@pytest.mark.parametrize("net,T", SEQ_CASES, ids=[c[0].stem for c in SEQ_CASES])
def test_seq_matches_python(tmp_path, net, T):
    """Slot refill: several trajectories back to back on one stream, restarting from the refill
    rule's RNG state, in the C copy's seq mode and in the Python specification."""
    from ssa_model.lane_a import run_sequence
    cfg = LaneConfig(count_bits=17)
    m = CompiledModel.from_net_file(net)
    f = tmp_path / "model.txt"
    f.write_text(export_text(m, cfg, T))
    counts = [3, 0, 5, 1]
    (tmp_path / "counts.txt").write_text(" ".join(map(str, counts)))
    first, seed = 7, 5
    env = dict(os.environ, PATH=str(MINGW) + os.pathsep + os.environ.get("PATH", ""))
    out = subprocess.run([str(EXE), str(f), str(seed), str(first), str(len(counts)), "seq",
                          str(tmp_path / "counts.txt"), "1"], capture_output=True, text=True, check=True,
                         env=env).stdout.strip().split("\n")
    want = []
    absorbed = 0
    for i, n in enumerate(counts):
        finals, stats = run_sequence(m, cfg, T, n, seed=seed, index=first + i)
        for xf, st in zip(finals, stats):
            want.append([first + i, st.events, st.t_final, st.stalls, st.truncated_to_zero, st.negative,
                         st.count_overflow, int(st.absorbed), st.gap_exceeded, *xf])
            absorbed += st.absorbed
    got = [[int(v) for v in line.split()] for line in out]
    assert got == want
    # back-to-back trajectories differ from each other (the stream continues)
    assert want[0][1:] != want[1][1:]
    if "decay" in str(net):
        assert absorbed > 0
