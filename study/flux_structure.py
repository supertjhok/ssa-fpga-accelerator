"""Flux structure of the benchmark networks: how much of the event flux a time-scale-separation reduction
(slow-scale SSA, stochastic QSSA, nested SSA) or a hybrid (ODE/CLE for high-copy reactions) could remove.
Uses netstat's reverse-pair and high-copy counters (K = 1, WMIN = 0). Writes results/flux_structure.json."""
import json, sys
sys.path.insert(0, "study")
from run_netstat import run
cases = [("multistate", 50, 200), ("vilar_oscillator", 100, 200), ("multisite2", 10, 200), ("egfr_net", 10, 40),
         ("BCR", 1, 8), ("fceri_gamma2", 100, 16)]
out = []
for name, T, E in cases:
    rec = dict(model=name, T=T, E=E)
    for nwin in (10, 100, 1000):
        d = run(name, T, E=E, wmin=0, nsamp=2, nwin=nwin)
        rec[f"net_share_w{nwin}"] = d["net_event_share"]
        rec.update(groups=d["groups"], paired_groups=d["paired_groups"], pair_event_share=d["pair_event_share"],
                   events_per_traj=d["events"] / d["trajectories"], high_copy_reactants=d["high_copy_events_reactants"],
                   high_copy_all=d["high_copy_events_all"])
    out.append(rec)
    print(f"{name:17s} T={T:<5} events/traj={rec['events_per_traj']:.3g} groups={rec['groups']} paired={rec['paired_groups']} "
          f"pair share={rec['pair_event_share']:.3f} net share w10/100/1000={rec['net_share_w10']:.3f}/{rec['net_share_w100']:.3f}/{rec['net_share_w1000']:.3f} "
          f"hi-copy(all touched >=10/100/1000)={[round(v,3) for v in rec['high_copy_all']]} reactants={[round(v,3) for v in rec['high_copy_reactants']]}", flush=True)
json.dump(out, open("study/results/flux_structure.json", "w"), indent=1)
