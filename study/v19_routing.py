"""Exercise real reference selection and exact fallback, including the idle 10G board."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

from ssafpga import Preferences, Session, StopRule, supervise

MODEL = Path(__file__).with_name("v19_competition.net")


def evaluate(n, accuracy, force=None):
    prefs = Preferences(n=n, order=2, threads=20, pilot_s=.25, metering="off", weight=0.,
                        mfk_ssa=True, accuracy=accuracy)
    start = perf_counter()
    with Session(MODEL, 1., prefs) as session:
        result = session.run(seed=23, force=force)
        data = result.to_json()
        json.dumps(data, default=float, allow_nan=False)
        elapsed = perf_counter() - start
    if result.n != n or not result.bias_check:
        raise RuntimeError("incorrect validation sample count")
    return dict(n=n, accuracy=accuracy, forced=force, chosen=result.plan.label(),
                candidates=result.profile["exact_costs"]["candidates"], check=result.bias_check,
                returned=list(result.provenance["engines"]), supervisor_s=elapsed)


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        supervise.LOG = Path(tmp) / "private.jsonl"
        rows = [evaluate(4096, .20), evaluate(2048, .11), evaluate(2048, .4, "mfk_ssa, then check on board_b")]
        prefs = Preferences(n=75, order=2, devices=("board",), stopping=StopRule(.001, batch=32), metering="off")
        with Session(MODEL, 1., prefs) as session:
            board = session.run(23)
        if board.n != 75 or board.profile["stopping"]["status"] != "unresolved":
            raise RuntimeError("expected an unresolved 75-path cap")
        output = dict(seed=23, trials=rows, strict_cap=dict(stopping=board.profile["stopping"], chunks=board.chunks))
        path = MODEL.parent / "results/v19_routing.json"
        path.write_text(json.dumps(output, default=float, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        for r in rows:
            print(r["chosen"], r["check"]["exact_n"], r["check"]["status"], r["returned"], r["supervisor_s"])
