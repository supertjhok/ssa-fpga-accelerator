# Stage 2: one Design A lane in RTL

**Goal** ([design_space.md §7](../docs/design_space.md)): RTL for one lane, bit-exact with the
stage-1 model, synthesised out of context on the ZC706 part (xc7z045ffg900-2) for real DSP, LUT,
BRAM and clock figures.

## Files

| File | What it is |
|---|---|
| [rtl/lane_a.sv](rtl/lane_a.sv) | The lane: one event per clock, `K_SLOTS` = 48 trajectories interleaved round-robin, 44-stage pipeline (no hazards: a slot reissues only after its write-back) |
| [rtl/ssa_common.sv](rtl/ssa_common.sv) | Delay lines, pipelined multipliers, round-to-24-bits, the segmented-polynomial unit (`−ln u` and `1/A`), xoroshiro128** state update |
| [gen_model.py](gen_model.py) | Writes `lane_model_pkg.sv` for a model: reaction structure, stoichiometry, default rate constants, coefficient ROMs, formats; and the slots' RNG states |
| [tb/tb_lane_a.sv](tb/tb_lane_a.sv) | Loads the slots, runs until all reach T, dumps each slot in the C copy's `traj` format |
| [sim.py](sim.py) | XSIM run + `stage1/c/lane_a.exe` on the same trajectories; every field of every slot must match |
| [synth_ooc.tcl](synth_ooc.tcl) | Out-of-context synthesis, placement and routing; utilisation, timing and power reports |

Run: `python stage2/sim.py MODEL.net T`. Synthesis: generate the package into a build directory, then
`vivado -mode batch -source ../../synth_ooc.tcl -tclargs 5.0 impl` from there.

## How the lane works

- **Issue.** Each clock, one slot reads its counts and RNG state from LUTRAM.
- **Propensities.** All M propensities are computed in parallel:
  - count products on DSPs, rounded to 24 bits, × the rate-constant mantissa on a DSP;
  - leading-one detection, then a 4-way max/min tree for the shared exponent E;
  - a two-stage barrel shift to align them;
  - a Kogge-Stone prefix sum.
- **Waiting time and selection** run alongside:
  - `−ln u` is computed from the first draw, early;
  - `1/A0` and the 49×49 selection multiply run after the prefix sums;
  - the selection compares every prefix sum against the target, then a priority encoder picks the
    reaction.
- **End of the event.** The time, counts and RNG state are read again by slot near the end, so they
  need no 44-stage delay lines. That is safe because nothing else writes the slot in between.
- **Write-back** applies the stoichiometry. It follows the specification's three outcomes:
  - absorbed: no statistics change;
  - stop at T: truncation and gap counters only;
  - event: everything updates.

## Results (2026-12-15)

**Bit-exact against the specification: all 8 models pass.** Every field of all 48 slots is
identical: event count, final time, stalls, truncations, negative and overflow counts, absorbed
flag, gap counter and final state. That is 2.34 × 10⁶ events in total.

| Model | T | Events | Events per clock |
|---|---:|---:|---:|
| birth–death | 2 | 1,047 | 0.61 |
| dimerisation (homodimer) | 5 | 3,324 | 0.80 |
| two-stage gene expression | 5 | 24,038 | 0.84 |
| telegraph | 20 | 1,447 | 0.66 |
| isomerisation, 10⁵ molecules | 0.05 | 320,834 | 0.97 |
| dimerisation, 4,000 molecules | 0.2 | 48,827 | 0.95 |
| multistate (9 / 18) | 2 | 421,806 | 0.98 |
| Vilar oscillator (9 / 16) | 5 | 1,517,257 | 0.94 |

Events per clock is below 1 only because slots finish at different times. In steady state the lane
does one event per clock.

**Out of context, multistate lane (M = 18), placed and routed at 200 MHz:**

| Resource | Used | Stage-1 estimate (cost_a.py) | Design-space estimate |
|---|---:|---:|---:|
| Timing | met, WNS +0.17 ns (207 MHz) | – | 200 MHz |
| DSP48E1 | 65 | 49 | 8 + 3M = 62 |
| LUT | 18,267 (incl. 3,071 LUTRAM/SRL) | – | 4 k + 150 M + 32 N ≈ 7 k |
| FF | 12,974 | – | – |
| BRAM tiles | 10.5 | 2 | 3 |
| Power (vectorless estimate) | 1.41 W dynamic + 0.21 W static | – | – |

**What fits on the XC7Z045.** After the about 25 k LUT shell:
- LUTs: 193 k / 18.3 k ≈ 10 lanes. This is now the binding resource.
- DSPs: 720 / 65 ≈ 11 lanes.

That is about 10 lanes × 2 × 10⁸ = **2 × 10⁹ events/s** on multistate. This matches the GPU's
throughput (1.8 × 10⁹), as the design-space note predicted.

**First energy indication (not a measurement).**
- Vivado's vectorless estimate is 1.4 W dynamic per lane, i.e. about 7 nJ/event.
- With 10 lanes, static power and the shell, the FPGA side would be around 8–10 nJ/event.
- The GPU bar is 25–40 nJ/event net and 50–70 gross. The claim stands or falls on the board's 12 V
  measurement in stage 3.

## Where the resources go, and what can come down

- **LUTs are 2.6× the design-space estimate.** The main suspects:
  - The Kogge-Stone prefix sum: M log M adders, about 18 × 5 × 53 ≈ 4.8 k LUTs. A Brent-Kung or
    ripple-pipelined prefix needs about 2M adders at the cost of more stages.
  - Eighteen 90-bit barrel shifters.
  - The selection comparators.
  - Three LUTRAM read ports on the 216-bit count memory.

  `-flatten_hierarchy rebuilt` scattered the logic across the delay-line instances in the report, so
  a per-block breakdown needs a run with hierarchy kept.
- **DSPs.**
  - 24-bit counts make the count products 25 × 25 signed, which takes 2 DSPs each. The models need
    13 bits, so 17-bit counts give 1 DSP each: −6 here.
  - `Wtau` = 17 would make L × R one DSP: −1 (bound 2^−18, still below 10⁻⁵ — check against the
    10⁻⁶ criterion before using it).
- **BRAM 10.5 vs 2.** The coefficient ROMs are being split or duplicated; worth a look, though BRAM
  is not scarce (545).

## Next

1. LUT diet: a cheaper prefix sum and per-block utilisation (synthesis with hierarchy kept). Aim
   for about 10 k LUT/lane, which would make DSPs binding again at about 11–14 lanes.
2. 17-bit counts as a build option when the model's range allows (stage1/ranges.py says 13 bits).
3. Vilar oscillator lane through the same flow (M = 16).
4. Stage 3: lanes behind the FDFD shell. Command FSM, slot refill, output path, ARM-side control,
   board power measurement.
