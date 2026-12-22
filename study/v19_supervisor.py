"""Exercise system v19 through the supervisor, with a private rate log."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

from ssafpga import Model, Preferences, StopRule, run, supervise
from ssafpga.engines import Problem, RssaCpu, STUDY
from ssafpga.model import bngnet


def competition(count):
    # Keep the initial slow propensity comparable as the fast pool grows.
    c = .001 * (128 / count)**2
    reactions = [bngnet.Reaction({0: 1}, {1: 1}, 1., 1., "1"),
                 bngnet.Reaction({0: 2}, {2: 1}, c, c / 2, repr(c / 2))]
    return Model(bngnet.Network("competition", ["A", "B", "C"], [count, 0, 0], reactions, {}), None)


def check(count, n, accuracy=None):
    model = competition(count)
    prefs = Preferences(n=n, threads=1, devices=("cpu",), order=2, metering="off", pilot_s=.25,
                        mfk_ssa=accuracy is not None, accuracy=accuracy or 0.,
                        stopping=StopRule(1.) if accuracy is None else None)
    start = perf_counter()
    r = run(model, 1., prefs, times=(.4, 1.), seed=23, verbose=False)
    data = dict(initial=count, n=r.n, supervisor_s=perf_counter()-start, production_and_check_s=r.wall_s,
                plan=r.plan.label(), returned=list(r.provenance["engines"]), seed=r.provenance["seed"],
                times=r.times, means=r.stats["mean"].tolist(), variances=r.stats["var"].tolist())
    if accuracy is None:
        data.update(stopping=r.profile["stopping"])
    else:
        data.update(hybrid=r.profile["mfk_ssa"], validation=r.bias_check)
        # A separate, same-size, single-thread exact call. Bypass planning
        # so that the baseline has no pilot, metering or logging overhead.
        baseline = RssaCpu().run(Problem(model, 1., times=r.times), n, 49, threads=1)
        data.update(direct_rssa_s=baseline.wall_s, direct_seed=baseline.seed,
                    direct_means=baseline.mom.mean.tolist(), direct_variances=baseline.mom.var.tolist())
    return data


if __name__ == "__main__":
    if not (STUDY / RssaCpu.exe).exists():
        raise RuntimeError("build study/hybrid.exe for this benchmark")
    with TemporaryDirectory() as folder:
        supervise.LOG = Path(folder) / "private.jsonl"
        rows = [check(128, 32768), check(128, 2048, .4), check(128, 128, .001),
                check(100000, 2048, .4)]
    print(json.dumps(rows, indent=2, allow_nan=False))
