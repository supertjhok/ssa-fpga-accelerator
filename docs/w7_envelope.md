# W7 v34 adaptive thinning and faster compilation

[Board measurements](../study/results/w7_envelope_board.json) ·
[Capacity and calibration](../study/results/w7_envelope_bringup.json) ·
[Experiment](../study/w7_envelope_board.py) ·
[Python API](../ssafpga/w7_envelope.py)

This report describes the original v34 rule. The current
[interval selector](w7_intervals.md) uses the same board image.
Pass `selector="v34"` to reproduce the original choice.

## ZC706 results over 10G

Across the three signalling experiments, v34 took **5.698 s** versus
**9.567 s** for v33. Throughput increased from 4.461 to 7.483 million
accepted events/s. The large FcεRI improvement came primarily from the
compiler. The ST improvement came primarily from tighter envelopes.
The two growth models had unchanged device times and slightly longer
end-to-end times.

The table compares fresh v33 and v34 candidate-time thinning runs.
The intervals column applies after the first group. Rates are millions
of accepted events per second including host work. Speedup divides
the mean v33 time by the mean adaptive time.

| Model | Intervals | v33 s | v34 s | v33 M/s | v34 M/s | Speedup |
|---|---:|---:|---:|---:|---:|---:|
| EGFR | 2 | 0.764 | 0.657 | 22.003 | 25.565 | 1.16× |
| FcεRI Gamma 2 | 1 | 4.793 | 1.845 | 0.192 | 0.483 | 2.60× |
| ST | 8 | 4.010 | 3.195 | 6.223 | 7.806 | 1.26× |
| Lu | 1 | 0.566 | 0.577 | 3.638 | 3.570 | 0.98× |
| Jia | 1 | 0.583 | 0.634 | 0.114 | 0.105 | 0.92× |

The single-interval control uses the v34 compiler and server with
tightening disabled. Device rates use the board run timer alone.

| Model | v33 compile s | v34 compile s | v34 single s | v33 device M/s | v34 adaptive device M/s |
|---|---:|---:|---:|---:|---:|
| EGFR | 0.137 | 0.032 | 1.030 | 31.818 | 34.763 |
| FcεRI Gamma 2 | 2.988 | 0.616 | 1.847 | 0.953 | 1.132 |
| ST | 0.034 | 0.015 | 3.988 | 6.345 | 8.075 |
| Lu | 0.019 | 0.014 | 0.597 | 15.559 | 15.559 |
| Jia | 0.017 | 0.019 | 0.560 | 5.603 | 5.603 |

**FcεRI Gamma 2.** The 58,276-reaction model occupied 15 pages. The
16-step MFK pilot used 116 evaluations. Cold selections fell from
2,763,014 to 1,151,134 per pass. Accepted events changed from 918,392
to 891,538 because the new layout maps random draws to different
channels. The v33 reverse pass included PL DRAM recalibration and took
5.069 s. The v33 forward pass took 4.518 s without recalibration, still
2.45 times the v34 mean. Both v34 modes chose the same numerical path.

**EGFR.** The v34 single-interval control included one recalibration,
taking 1.433 s versus 0.626 s in reverse. Four additional runs in the
order 1, 2, 2, 1 took 0.697, 0.645, 0.649 and 0.635 s. Two intervals
saved 54 ms of device execution but added 53 ms of setup. The evidence
supports the compiler improvement. The value of splitting this case is
uncertain.

**ST.** The automatic choice reduced proposals from 208.13 to 161.92
million. Two extra runs with fixed counts from the first group took
3.024 s at eight intervals and 2.912 s at sixteen. This model benefits
from starting with tighter envelopes. The counter policy has to pay for
one whole group before it knows this. For repeated ensembles on this
model, setting `steps=16` is a reasonable starting point.

**Lu and Jia.** Neither model benefited from subdividing the horizon
according to the policy. Each run includes 256 host submissions. The
same one-interval work and endpoint digests were reproduced, and the
Jia time difference of 51 ms was outside the device timer.

### Scope and checks

The [v31 definitions](w7_volume.md) use published signalling networks
with experimental volume perturbations and two published growth laws
before division or replication. Each signalling model uses 96
trajectories and each growth model uses 4,096. The two timed passes
repeat seeds in opposite model and mode order. They are timing repeats
of one sample. End-to-end timing includes uncached compilation, layout,
upload, all groups, policy selection, table generation, 10G readback
and observable reduction. It excludes file parsing, process startup,
image activation and C verification. The two recalibrations above are
included. Total throughput divides summed events by summed elapsed time.

The 30 primary runs and six extra controls executed 385,812,823
accepted events across 51,456 trajectories including repeats. All
final populations matched fixed-point C. Segmented groups also matched
checksums and work counters at every boundary. The six adaptive endpoint
means differed from the archived continuous references by at most 1.27
standard errors. These comparisons test selected means, with the same
reference samples and moment equations as the [v33 study](w7_boundary.md).
They cannot establish full distributional equivalence.

The static capacity test passed at 61,440 reactions, 4,096 species,
245,760 edges, 128 pages and 16 slots. The server also passed the DRAM
recalibration and restore checks. v34 image activation took 80.03 s.

## How the solver adapts

The [v33 FPGA](w7_boundary.md) already supports a programmable table for
acceptance at each candidate timestamp. v34 uses the same bitstream
(`55CB0101` at 166.67 MHz) with ARM server 34. The version read over 10G
distinguishes the two bundles. The topology, all rates, time laws,
assignments, initial counts, pages and streams remain runtime inputs.

The first 16-slot group runs with one envelope over the entire horizon.
Its trajectories count towards the result. Only subsequent independent
groups use its work counters to choose 1, 2, 4, 8 or 16 equal intervals.
Each call is a single 10G transaction even when it has multiple intervals.
The policy uses the observed proposals P and accepted events A. With
normalized time in [0,1] and rate multipliers f, it estimates avoidable
proposals as the smaller of P − A and P times the largest
`1 − mean(f) / max(f)` across the varying classes. This is an optimistic
estimate when fixed-rate channels dominate. The cost model minimizes

```text
18 ns × avoidable proposals / intervals + (intervals − 1) × boundary cost
boundary cost = 350 µs + 2 µs × reactions + 5 µs × species + 300 µs × classes
```

These are heuristic costs. They depend on the 10G host and board.
The choice uses counts so the same first seed reproduces the decision
without depending on wall-clock jitter. An explicit interval count
bypasses the decision.

For an interval [a,b], the ARM scales each original uploaded peak
coefficient by `max(f(a), f(b)) / max(f(0), f(1))`. It also loads a
local inverse table with the time origin reset to a. Within each
interval the FPGA evaluates the ratio of the local peak to the
instantaneous rate at every proposal. The population bounds and
selection trees use [v32 incremental repair](w7_boundary.md).
A proposal crossing a boundary is discarded. New independent streams
begin the next interval from the retained molecule counts. Group and
interval indices use distinct streams. The numerical limits of v33
still apply, including three varying classes, order up to three for
varying channels, order four for static channels and a coefficient
range below 32-fold. The implementation interpolates the inverse rate
and quantizes coefficients. It does not freeze rates at interval averages.

## Compilation

v34 applies the time dilation and peak multipliers while encoding each
channel. This eliminates the second rate compilation and the temporary
rate patch. Up to five pages fit in the resident selector, so v34 uses
input order for these networks. For larger models it ranks reactions by
predicted firing activity from a diagonal MFK prefix capped at 16
accepted steps and 512 evaluations. It packs high-activity reactions
first and preserves input order inside each page. If prediction fails,
it uses input order. The original v33 compiler searched multiple layouts
and evaluated repair and population traffic for each. The shorter policy
trades that search for a single candidate and can change the seed-to-path
mapping. The solver retains the automatic sparse versus dense bound policy.

## Running a model

Use a parsed mass-action model with prescribed positive linear or
exponential compartment volumes and an active v34 server. For a plain
network pass `laws={reaction_index: (Volume(fold, kind), power)}` with
zero-based indices and `Volume` from `ssafpga.w7_volume`. Unassigned
channels remain fixed. Use a separate plan for each ensemble.

```python
from ssafpga import ddr, net, w7_envelope

plan = w7_envelope.compile_model(model, T, selector="v34")
link = net.Link()
try:
    ddr.upload(link, plan.program)
    for seed in (8011, 8101):
        row, counts = plan.run(link, seed=seed, slots=16)
        print(row["intervals"], row["events"], plan.steps)
        plan.verify(row, counts)  # optional C replay outside the timer
finally:
    link.close()
```

Reusing a seed requires disjoint stream ranges. With a single seed,
reserve up to 16 × slots streams per call in the `first` argument.
Use the plan to submit the job. Running the uploaded envelope alone
omits the time-dependent acceptance factors.

## Reproduction

Use the inputs and network setup from [the v31 study](w7_volume.md)
and the verified v33 archive. The verifier needs the updated C mirror
to accept both continuing populations and time-dependent acceptance.
Only the image loader uses the programming cable. All test workloads
and readbacks use 10G. Use an empty results directory.

```powershell
python -c "from ssafpga import build_c; build_c(lane_b=True)"
./stage3/arm/build_ssab.ps1 -Envelope
python stage3/run_w7_ddr.py --envelope --load --check-capacity --slots 16 --repeats 1
python study/w7_envelope_board.py --run 34 --order forward
python study/w7_envelope_board.py --run 34 --order reverse
python study/w7_envelope_board.py --sensitivity
python stage3/run_w7_ddr.py --thin --load --slots 16 --repeats 1
python study/w7_envelope_board.py --run 33 --order reverse
python study/w7_envelope_board.py --run 33 --order forward
python study/w7_envelope_board.py
```
