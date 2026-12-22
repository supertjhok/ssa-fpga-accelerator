"""Predeclare exact CUDA or checked CUDA production without observing production samples."""
import math
from dataclasses import replace

from . import v19_cost


def choose(p, prefs, cells, warm=False):
    from .supervise import _n_check, _check_targets
    from .cuda_mfk import WORKER, model_error
    if ("gpu" not in prefs.devices or prefs.stopping or prefs.n is None or prefs.precision is not None
            or not math.isfinite(prefs.accuracy) or prefs.accuracy <= 0):
        raise ValueError("gpu-auto requires GPU permission, positive accuracy, fixed n and no stopping rule")
    power = prefs.check_power if prefs.check_power is not None else .95
    if not 0 < power < 1 or prefs.check_stages not in (1, 2):
        raise ValueError("invalid GPU validation settings")
    prefs = replace(prefs, devices=("gpu",), check_power=power, mfk_device="gpu")
    n = prefs.n
    check = _n_check(prefs, n, cells)
    reason = model_error(p)
    if not WORKER.is_file():
        reason = "CUDA MFK worker unavailable"
    if not reason and (check >= n or prefs.order > 2):
        reason = "full reference budget or higher moments"
    if reason:
        return replace(prefs, mfk_ssa=False), dict(choice="dm_gpu", reason=reason, check_n=check)
    events, source = v19_cost._work(p, {}, None)
    targets = _check_targets(check, prefs.check_stages)
    batches = [a-b for a, b in zip(targets, [0]+targets)]

    def elapsed(sizes):
        # Both strategies need the same exact worker. Its initialization cancels.
        return sum(v19_cost._estimate("dm_gpu", p, prefs, sizes, events, True, prefs.persistent_cuda, 1, None)[1])

    full = elapsed([n])
    reference = elapsed(batches)
    topup = elapsed([n-targets[0]])
    # Conservative single-device priors calibrated on the RTX 4060 Ti.
    # Use the zero-bias miss probability only to price the possible top-up.
    production = (.002 + n / 4e6 * max(1., p.M/2) * len(p.times)) + (0. if warm else .15)
    estimate = production + reference + (1-power)*topup
    if source.startswith("uncertain"):
        reason = "uncertain event estimate"
    elif not prefs.fallback_exact or topup > prefs.fallback_max * (production + reference):
        reason = "insufficient exact fallback allowance"
    elif estimate >= .9*full:
        reason = "less than 10% predicted savings"
    decision = dict(choice="dm_gpu" if reason else "mfk_ssa", reason=reason or "lower expected checked cost",
                    check_n=check, check_power=power, exact_s=full, reference_s=reference,
                    topup_s=topup, production_s=production, expected_s=estimate, warm=warm)
    return replace(prefs, mfk_ssa=not reason), decision
