"""The GPU direct method on plain networks sums propensities exactly (stage0/cuda/ssa_dm.cu, -DFIXED)."""
import json
import os
import subprocess

import pytest

from ssafpga import engines as E

RATE = 1e3


def run(tmp_path, n_a, birth, tiny, T, n=2000, exe=None):
    """0 -> A (birth), A -> A + B (1), 2C -> 0 (tiny); flat format: rate, reactants, net change, dependents."""
    exe = exe or E.GPU_EXE
    if not exe.is_file():
        pytest.skip(f"build {exe.name} on a CUDA host")
    f = tmp_path / "net.flat"
    f.write_text(f"3 3\n{n_a} 0 2\n{birth} 0 1 0 1 1 1\n1 1 0 1 1 1 1 0\n{tiny} 1 2 2 1 2 -2 1 2\n")
    return subprocess.run([str(exe), str(f), repr(T), str(n), "5"], capture_output=True, text=True,
                          env=dict(os.environ, SSA_MOMENTS="1"), timeout=60)


def result(r):
    assert r.returncode == 0, r.stderr
    return json.loads(r.stdout.strip().splitlines()[-1])


def z(d, i, mean, var):
    return abs(d["mom"]["mean"][i] - mean) / (var / d["trajectories"]) ** .5


def test_total_outgrows_the_unit_and_the_run_restarts(tmp_path):
    T = 20.                                   # a0 grows from 1e3 to 2.1e4; the first unit holds 1.6e4
    d = result(run(tmp_path, 0, RATE, 1e-9, T))
    assert d["acc"] == "uint64" and d["restarts"] == 1 and d["negative_counts"] == 0
    assert z(d, 0, RATE * T, RATE * T) < 4.5
    assert z(d, 1, RATE * T ** 2 / 2, RATE * T ** 2 / 2 + RATE * T ** 3 / 3) < 4.5


def test_rates_too_far_apart_are_refused_and_run_in_double(tmp_path):
    assert run(tmp_path, 0, 1e9, 1e-9, 1e-6).returncode == 3
    d = result(run(tmp_path, 0, 1e9, 1e-9, 1e-6, exe=E.GPU_DOUBLE_EXE))
    assert d["acc"] == "double" and z(d, 0, 1e3, 1e3) < 4.5


def test_small_propensities_behind_large_ones_still_fire(tmp_path):
    """300 slow reactions listed after fast ones: 1e-3 each against a total of 3e5, below float32 resolution."""
    M, T, fast = 300, 2., 1e5
    lines = [f"{M + 3} {M + 3}", " ".join(["0"] * (M + 3))]
    for j in range(M + 3):
        lines.append(f"{fast if j < 3 else 1e-3} 0 1 {j} 1 0")
    f = tmp_path / "wide.flat"
    f.write_text("\n".join(lines) + "\n")
    if not E.GPU_EXE.is_file():
        pytest.skip("build ssa_dm_fx.exe on a CUDA host")
    d = result(subprocess.run([str(E.GPU_EXE), str(f), repr(T), "2000", "5"], capture_output=True, text=True,
                              env=dict(os.environ, SSA_MOMENTS="1"), timeout=60))
    assert d["blocks"] > 0
    slow, mean = sum(d["mom"]["mean"][3:]), M * 1e-3 * T
    assert abs(slow - mean) < 4.5 * (mean / 2000) ** .5
    assert z(d, 0, fast * T, fast * T) < 4.5
