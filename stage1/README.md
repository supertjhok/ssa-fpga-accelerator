# Stage 1: bit-exact model of the hardware lane

**Goal** ([design_space.md §7](../docs/design_space.md)): a software model that computes exactly
what the hardware will compute, validated statistically against exact answers. Number formats are
then fixed by a precision study run on it. The RTL of stage 2 must match it bit for bit.

Scope so far: **Design A** (ensemble direct method, all propensities recomputed every event), the
small-network class chosen to start with.

## Files

| File | What it is |
|---|---|
| [ssa_model/lane_a.py](ssa_model/lane_a.py) | **The specification.** One Design A event in integer arithmetic; the module docstring lists every step. |
| [ssa_model/xoroshiro.py](ssa_model/xoroshiro.py) | xoroshiro128** uniform generator. One stream per trajectory, 2^64 steps apart. The jump is computed from the generator's own GF(2) matrix and cross-checked against Vigna's constants. |
| [ssa_model/funcunit.py](ssa_model/funcunit.py) | Segmented-polynomial function units: `−ln u` and `1/A` (Lee et al. 2006 structure). Segments, degree and widths are parameters. |
| [c/lane_a.c](c/lane_a.c) | C copy, bit-identical, OpenMP over trajectories. Reads the model and tables written by `lane_a.export_text`. Build: `gcc -O2 -fopenmp -o lane_a.exe lane_a.c` (MSYS2 mingw64). |
| [precision.py](precision.py) | Precision study driver: one parameter changed at a time from the reference, on the exact-answer models including two large-count stress models; max \|z\| per cell |
| [bounds.py](bounds.py) | Direct worst-case and mean rate errors of each format (closed form, or a dense sweep of the function units) |
| [ranges.py](ranges.py) | Count and propensity ranges of the benchmark models (largest count, widest propensity gap per event, truncations, overflows) |
| [cost_a.py](cost_a.py) | First-order DSP48E1 count per lane from the formats (multiplies only; stage 2 replaces it with synthesis) |
| [validate.py](validate.py) | Mean and variance at T against exact answers, for the five test models of `stage0/test_models.py` |
| [tests/](tests/) | pytest: generator (matrix jump = stepping = Vigna), function-unit accuracy and monotonicity, C = Python trajectory by trajectory |

## The arithmetic in one paragraph

- **Propensities.** `P_j = C_j · h_j(x)` is an exact integer: `C_j` is the 24-bit mantissa of
  `c_j = C_j · 2^ce_j`, and `h_j` is 1, x, x·y or x(x−1)/2.
- **Shared exponent.** Each event, a per-trajectory exponent E = max_j(bitlen(P_j) + ce_j) aligns
  all propensities to `A_j < 2^52`, truncating. E can rise and fall. The sum `A0` is exact.
- **Selection** is exact given the `A_j`: target = ⌊r·A0/2^64⌋, then a prefix search.
- **Waiting time.** `τ = −ln u · (1/A0) · 2^(W−E)` uses a 53-bit uniform, the two function units
  (about 2^-25 accurate at the defaults), and rounding to a 64-bit fixed-point time.
- **Recorded per trajectory:** stalls (τ rounded to 0), propensities truncated to zero, count
  overflow and negative counts.

## Status (2026-12-14)

| Check | Result |
|---|---|
| Generator: matrix jump vs stepping (2^0…2^8), vs Vigna's constants | Pass |
| `−ln u`: max error over 2 × 10⁴ inputs, all exponent paths; monotone for U < 2^16 | < 5 × 10⁻⁸; monotone |
| `1/A`: max relative error | < 5 × 10⁻⁸ |
| C = Python, trajectory by trajectory (6 models incl. multistate) | Pass: identical events, final time, statistics and state |
| Statistics, small runs (K = 300–2,000): dimerisation, birth–death, telegraph, isomerisation | All \|z\| ≤ 1.0 |
| Rate-constant rounding, Mc = 24 (multistate) | ≤ 2.2 × 10⁻⁸ relative |
| Speed of the C copy, multistate, 1 thread | 8.7 × 10⁶ events/s (Python: 2.5 × 10⁵) |

## Format knobs in the model

All are in `LaneConfig` and in the C copy, and default to "exact":

| Knob | Meaning | Reference |
|---|---|---|
| `W` | width of the aligned propensities A_j | 52 |
| `Mc` | mantissa bits of each rate constant | 24 |
| `Hm` | significant bits kept in h_j before × C_j (so one DSP forms P_j) | exact |
| `Wsel` | bits of r and A0 in the selection multiply | 64 × full |
| `Wtau` | bits of −ln u and 1/A0 in the waiting-time multiply | full |
| `count_bits` | species count width (overflow is flagged, not wrapped) | 32 |
| function units | segments 2^k, degree, coefficient widths | k = 8, degree 2 |

Coefficients are now stored at per-term scale, so the higher-order terms are narrower: −ln u
45/37/28 bits, 1/A 39/31/23 bits (k = 8, degree 2).

## DSP budget (first-order, [cost_a.py](cost_a.py))

| Model (M reactions) | Reference formats | 24-bit counts, Hm 24, Mc 17, Wsel/Wtau 32 | 20-bit counts, Hm/Mc 17, Wsel/Wtau 24 |
|---|---:|---:|---:|
| multistate (18) | 105 DSP/lane → 6 lanes | 49 → 14 lanes | 45 → 16 lanes |
| Vilar oscillator (16) | 77 → 9 lanes | 39 → 18 lanes | 35 → 20 lanes |
| multisite2 (288) | 1,179 → none | 497 → 1 lane | 493 → 1 lane |

720 of the 900 DSPs are assumed free for lanes. The per-reaction propensity multiplies dominate,
while the function units cost only 9 DSPs. So Design A (all propensities recomputed every clock)
only suits networks of a few tens of reactions; multisite2 and above go to Design B.
Whether the trimmed formats are statistically invisible is what precision.py measures.

## Precision study results (2026-12-14)

**Validation at full size passes.** At the reference formats, all 7 exact-answer models pass with
max |z| ≤ 2.2 over means and variances, with K = 20,000 trajectories each and about 10¹⁰ events in
total ([results/precision_sweep.md](results/precision_sweep.md)). The large-count models resolve a mean to
about 2 × 10⁻⁵ relative.

**But the stationary test is weak.** It only catches errors of about 10⁻³ or larger:
- It flags h_j rounded to 6–8 bits, the selection multiply cut to 12 bits, and rate constants
  with 6-bit mantissas.
- It misses everything finer.
- It cannot see waiting-time errors at all, because a stationary law barely depends on them.

So the formats are chosen from direct bounds instead, cross-checked by a sharper simulation
statistic.

**The criterion.** Every approximation in the lane equals the exact SSA on a perturbed model,
a_j(x)(1 + d). So each format is chosen to keep the state-dependent |d| ≤ 10⁻⁶. That is invisible in
runs of up to about 10¹² events, which is hours of board time. It is also far below how well any
rate constant is known.

**Bounds** ([bounds.py](bounds.py)):

| Knob | max \|d\| | Note |
|---|---|---|
| Mc = 17 | 3.8 × 10⁻⁶ | per reaction, fixed: a 6-significant-digit rate constant |
| Hm = 24 / 20 / 16 / 8 | 3 × 10⁻⁸ / 4.8 × 10⁻⁷ / 7.6 × 10⁻⁶ / 2 × 10⁻³ | state-dependent |
| 1/A unit, k = 8 deg 2 / k = 5 deg 2 / k = 3 deg 2 / k = 8 deg 1 | 2 × 10⁻⁹ / 9 × 10⁻⁷ / 5 × 10⁻⁵ / 1.9 × 10⁻⁶ | state-dependent (through A0's mantissa) |
| Wtau = 32 / 24 / 21 / 18 / 12, on 1/A | 2 × 10⁻⁹ / 6 × 10⁻⁸ / 4.8 × 10⁻⁷ / 3.8 × 10⁻⁶ / 2.4 × 10⁻⁴ | state-dependent |
| −ln u, k = 8 deg 1 | mean bias 1.6 × 10⁻⁷ | depends on u, not the state; stretches time uniformly |
| W, Wsel | 2^−(W − g) on a propensity g binades below the largest | needs W ≥ g + 20; g is measured per model ([ranges.py](ranges.py)) |

**The cross-check uses common random numbers.** Every configuration uses the same random streams.
A change that only touches the waiting time leaves the jump chain identical, so the event count over
[0, T] measures the time bias almost without noise. The paired event counts track the bounds:

| Config | Paired event-count change | Bound |
|---|---|---|
| `rc_k=3` | −3.3 × 10⁻⁵ on isomerisation_big | 5.2 × 10⁻⁵ |
| `Wtau=12` | −6.6 × 10⁻⁵ on dimerisation_big | 2.4 × 10⁻⁴ |
| `nl_deg=1` | −1.6 × 10⁻⁷ | predicted bias, correct sign |
| `Wtau=18` | ≤ 1.3 × 10⁻⁷ | – |

**Recommended Design A formats:**

| Setting | Value |
|---|---|
| Species counts | 24-bit, overflow flagged; 17-bit where the model allows |
| `Mc` | 17 |
| `Hm` | 24 (h_j × C_j is one DSP at 24 × 17) |
| `W` | 48 (was 32 until the ranges below were measured) |
| `Wsel` | 48 (was 32) |
| `Wtau` | 24 |
| Function units | k = 8, degree 2 (one BRAM each) |

Worst state-dependent |d|: 6 × 10⁻⁸ from `Wtau`, and 2^−(48−25) = 1.2 × 10⁻⁷ for the smallest
propensity of multistate. The fixed rate-constant error is 3.8 × 10⁻⁶.
The cost is 49 DSP per lane for multistate and 39 for Vilar, i.e. 14 and 18 lanes in 720 DSPs
(17 and 20 with 17-bit counts).

**Model ranges** ([results/ranges.json](results/ranges.json), stage-0 T, recommended formats):

| Model | Largest count | Widest propensity gap in one event | Truncated to zero / overflow |
|---|---:|---:|---|
| multistate | 5,360 (13 bits) | 25 binades | 0 / 0 |
| Vilar oscillator | 2,646 (12 bits) | 21 | 0 / 0 |
| multisite2 | 5,360 (13 bits) | 22 | 0 / 0 |
| egfr_net (Design B) | 1,200,000 (21 bits) | 41 | 0 / 0 at W = 48; 1.8 × 10⁸ at W = 32 |

- 17-bit counts suffice for the Design A models.
- **The gap is why W went from 32 to 48.** At W = 32 a propensity 25 binades below the largest
  keeps 7 bits: up to 0.8 % truncation error. That reaction is rare but not negligible over 10¹²
  events. W = Wsel = 48 keeps 23 bits on it, for 2 more DSPs per lane.
- The lane should also count events whose gap exceeds W − 20, so a model outside this range shows
  up in the run statistics. (Not yet in the model.)
- egfr_net's 41-binade range is one more reason Design B stores an exponent per propensity.

**Time-dependent exact tests also pass.** Two more tests have exact laws at a finite time:
- birth–death from 0 at T = 5: Poisson(100(1 − e^−0.5)).
- isomerisation of 10⁵ molecules started all-A, at T = 0.3: Binomial.

Both pass at the reference and the recommended formats (max |z| ≤ 1.0;
[results/precision_transient.md](results/precision_transient.md) sweeps every knob). They are blunt
too. At K = 20,000 they resolve a time error of only about 7 × 10⁻⁵, so even `rc_k=3` passes.
Statistical tests of this size cannot validate formats at the 10⁻⁶ level. The bounds carry that
claim; the tests confirm the lane is the right process.

**The recommended formats are now the `LaneConfig` defaults and are validated.**
- At those defaults, C = Python still holds trajectory by trajectory, and all 7 exact-answer models
  pass at K = 20,000 (max |z| 2.2; [results/precision.md](results/precision.md)), as do the two
  time-dependent tests below.
- Paired event counts move by at most 2.7 × 10⁻⁶ relative. That is two_stage, where Mc = 17 changes
  the jump chain and the paths diverge.

## Next

1. Add the gap-exceeded counter to the model, then start stage 2 (RTL of one lane).
4. Then stage 2: one lane in RTL, out-of-context synthesis, XSIM against `lane_a.exe` traces.
