"""Stochastic reaction networks on CPUs, CUDA GPUs and Zynq FPGA boards.

    from ssafpga import Model, Preferences, run

    if __name__ == "__main__":
        m = Model.load("stage0/models/vilar_oscillator.net")
        result = run(m, T=50, prefs=Preferences(devices=("cpu",), n=10000))
        print(result.report())

See docs/python_api.md.
"""
from .hw import CheckResult, LaneSpec, check_rtl, check_top, run_board
from .model import IMAGES, Model, Reaction
from .simulate import Ensemble, Trajectory, build_c, simulate, trajectories

__all__ = ["Model", "Reaction", "Preferences", "Plan", "Result", "Session", "run", "partition", "image_inventory",
           "IMAGES", "simulate", "trajectories", "Ensemble", "Trajectory",
           "build_c", "check_rtl", "check_top", "run_board", "LaneSpec", "CheckResult"]
__version__ = "0.1.0"


def __getattr__(name):
    # Keep the lightweight direct-lane tools independent of supervisor imports.
    if name in ("Preferences", "Plan", "Result", "Session", "run"):
        from . import supervise
        return getattr(supervise, name)
    raise AttributeError(name)


def partition(model: Model, T: float, capacity: int = 4096, *, slots: int = 16, cache: bool = True) -> dict:
    """Plan adaptive DDR residency offline. Order lists original zero-based reaction indices."""
    from . import ddr, images
    program = ddr.compile_model(model, T, capacity, variant=images.W7_DDR_PREFETCH, cache=cache)
    decision = program.residency(slots)
    return dict(program.plan, T=T, pins=decision["pins"], sizes=program.sizes, order=program.order,
                decision=decision, slots=slots, cache=program.cache_status,
                ticket=program.ticket)


def image_inventory() -> list[dict]:
    """Check installed release manifests and payload hashes without contacting the board."""
    from . import images
    return images.inventory()
