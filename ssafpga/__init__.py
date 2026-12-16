"""ssafpga: Gillespie SSA on the ZC706, with its bit-exact software model.

    from ssafpga import Model, simulate
    m = Model.load("stage0/models/vilar_oscillator.net")
    ens = simulate(m, T=50, n=10000)
    print(ens.table())

See docs/python_api.md.
"""
from .hw import CheckResult, LaneSpec, check_rtl, check_top, run_board
from .model import IMAGES, Model, Reaction
from .simulate import Ensemble, Trajectory, build_c, simulate, trajectories

__all__ = ["Model", "Reaction", "IMAGES", "simulate", "trajectories", "Ensemble", "Trajectory",
           "build_c", "check_rtl", "check_top", "run_board", "LaneSpec", "CheckResult"]
__version__ = "0.1.0"
