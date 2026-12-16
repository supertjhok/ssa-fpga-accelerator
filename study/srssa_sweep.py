"""Shared-interval (SRSSA) sweep: acceptance and bound work against ensemble size K. Appends to results/srssa_K_sweep.jsonl."""
import json, sys
sys.path.insert(0, "study")
from run_netstat import run
cases = [("multisite2", 10, 512), ("egfr_net", 10, 256), ("BCR", 0.1, 256), ("fceri_gamma2", 10, 64)]
for name, T, ntraj in cases:
    for delta in (0.1, 0.2):
        for K in (1, 4, 16, 64, 256):
            if K > ntraj:
                continue
            E = max(ntraj // K, 4)
            d = run(name, T, K=K, E=E, wmin=0, delta=delta, nsamp=2)
            r = dict(model=name, T=T, K=K, E=E, delta=delta, acc=d["acceptance"], quick=d["quick_accept"], exits=d["exits_per_event"],
                     bupd=d["bound_updates_per_event"], dm=d["dm_updates_per_event"], wall=d["wall_s"])
            with open("study/results/srssa_K_sweep.jsonl", "a") as f:
                f.write(json.dumps(r) + "\n")
            print(f"{name:13s} delta={delta} K={K:3d} E={E:3d} acc={r['acc']:.4f} quick={r['quick']:.4f} exits/ev={r['exits']:.5f} bupd/ev={r['bupd']:8.3f} dm/ev={r['dm']:7.1f} wall={r['wall']:.1f}", flush=True)
