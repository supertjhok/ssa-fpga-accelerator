"""Verify W7 automatic DDR selection on the published networks over 10G.

Planning is the default. --run permits image changes and checks each result
against the fixed-point C reference. Start on a verified v27 or v28
server to exercise switching in both directions.
"""

import argparse
import json
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from study.w7_ext import source
from ssafpga import Model, Preferences, Session, StopRule, ddr, images, net, supervise as S


def live():
    link = net.Link()
    try:
        ident = link.info()["image_id"]
        variant = images.live_variant(link, ident)
        if variant is None:
            raise ValueError("unknown image or server version")
        ddr.require_idle(link, variant)
        return variant
    finally:
        link.close()


def check(name, horizon, stopping, expected, bounds, execute, *, model=None):
    model_input = source(name) if model is None else model
    if model is None:
        model = Model.load(model_input)
    # Only use stopping here for models conserving constituent molecules.
    limit = sum((s.count(".") + 1)*x for s, x in zip(model.network.species, model.network.x0))
    rule = StopRule(1., batch=16, bounds=(0., float(limit))) if stopping else None
    prefs = Preferences(n=16, devices=("board",), accuracy=0., board_image="auto",
                        metering="off", order=2, stopping=rule)
    before = live()
    with Session(model_input, horizon, prefs) as session:
        planned = session.run(8011, plan_only=True)
        choice = planned.profile["board_images"][0]
        if (live() != before or choice["image"] != expected or choice["bounds"] != bounds):
            raise RuntimeError((name, before, choice))
        row = dict(model=name, T=horizon, stopping=stopping, initial=before, planned=expected,
                   bounds=bounds, copies=sum(model.network.x0), species=len(model.network.x0))
        row["copy_profile"] = choice["copy_profile"]
        print("plan", row, flush=True)
        if not execute:
            return row
        result = session.run(8011)
        (chunk,) = result.chunks
        info = chunk["w7"]
        if (live() != expected or result.n != 16 or info["image_id"] != images.RELEASES[expected]
                or info["bounds"] != bounds or info["path"] != "10G"
                or info["programmed"] != (expected != before)):
            raise RuntimeError((name, before, info))
        program = ddr.compile_model(model, horizon, variant=expected)
        ref = program.lane.run(16, chunk["seed"], first=chunk["first"], deferred=True)
        if chunk["work"] != ref["events"]:
            raise RuntimeError("event count mismatch")
        x = np.asarray(ref["final"], dtype=float)
        for key, values in (("mean", x.mean(0)), ("var", x.var(0, ddof=1))):
            np.testing.assert_allclose(result.stats[key], values, atol=1e-12, rtol=1e-12)
        row.update(image_id=f'{info["image_id"]:08X}', switched=info["programmed"],
                   events=ref["events"], seed=chunk["seed"], first=chunk["first"],
                   checked_moments=2*x.shape[1])
        print("verified", row, flush=True)
        return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", action="store_true", help="allow dispatch and image changes")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        os.environ["SSA_MODEL_CACHE"] = str(Path(tmp)/"cache")
        S.LOG = Path(tmp)/"run.jsonl"
        rows = []
        cases = [
            ("BCR", .1, False, images.W7_DDR_EXT, "legacy"),
            ("egfr_net", 1., True, images.W7_DDR_EXT, "legacy"),
            ("fceri_gamma2", 10., True, images.W7_DDR_SPARSE, "sparse"),
            ("fceri_gamma2", 10., False, images.W7_DDR_SPARSE, "sparse"),
        ]
        if live() == images.W7_DDR_EXT:
            cases = cases[2:] + cases[:2]
        for case in cases:
            rows.append(check(*case, args.run))
            if args.output:
                args.output.write_text(json.dumps(rows, indent=2) + "\n")
