"""Where the external tools are. Each path can be overridden by an environment variable; the
defaults are the locations used while the project was developed (Windows, Vivado/Vitis 2026.1,
MSYS2 mingw64). `ssafpga config` prints what is in effect and whether each one exists.

The stage scripts (stage1/, stage2/, stage3/) read the same variables.
"""
from __future__ import annotations

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]          # the repository


def _path(var: str, default: str) -> Path:
    return Path(os.environ.get(var, default))


VARS = {
    "SSA_VIVADO_BIN": ("C:/AMDDesignTools/2026.1/Vivado/bin", "Vivado (xvlog, xelab, xsim, vivado)"),
    "SSA_VITIS_BIN": ("C:/AMDDesignTools/2026.1/Vitis/bin", "Vitis (vitis, xsdb)"),
    "SSA_MINGW_BIN": ("C:/msys64/mingw64/bin", "gcc with OpenMP, and the runtime DLLs of lane_a.exe"),
    "SSA_ARM_WORK": ("C:/temp/ssa_arm", "ARM build workspace (ws/) and board run files (run/)"),
    "SSA_VETH": ("C:/temp/fdfd_board_build/verilog-ethernet",
                 "verilog-ethernet checkout (commit 77320a9), for the 10G images"),
    "SSA_FDFD_ZC706": ("C:/dev/FDFD_PE_ZC706/boards/zc706",
                       "FDFD_PE's boards/zc706 (10G PHY wrapper, Si5324 start-up, GTX wizard script)"),
}


def vivado_bin() -> Path:
    return _path("SSA_VIVADO_BIN", VARS["SSA_VIVADO_BIN"][0])


def vitis_bin() -> Path:
    return _path("SSA_VITIS_BIN", VARS["SSA_VITIS_BIN"][0])


def mingw_bin() -> Path:
    return _path("SSA_MINGW_BIN", VARS["SSA_MINGW_BIN"][0])


def arm_work() -> Path:
    return _path("SSA_ARM_WORK", VARS["SSA_ARM_WORK"][0])


def lane_exe() -> Path:
    """The C copy of the lane (build it with `ssafpga build-c`)."""
    return ROOT / "stage1" / "c" / "lane_a.exe"


def tool_env() -> dict:
    """The environment for lane_a.exe: mingw first on PATH, for its OpenMP runtime."""
    return dict(os.environ, PATH=str(mingw_bin()) + os.pathsep + os.environ.get("PATH", ""))


def summary() -> list[tuple[str, Path, bool, str]]:
    rows = [(v, _path(v, d), _path(v, d).exists(), what) for v, (d, what) in VARS.items()]
    rows.append(("lane_a.exe", lane_exe(), lane_exe().exists(), "C copy of the lane (ssafpga build-c)"))
    return rows
