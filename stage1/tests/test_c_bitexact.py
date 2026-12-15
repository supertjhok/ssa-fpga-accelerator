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
EXE = HERE / "c" / "lane_a.exe"
MINGW = Path(r"C:\msys64\mingw64\bin")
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
