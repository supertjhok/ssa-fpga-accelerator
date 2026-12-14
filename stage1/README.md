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

## Next

1. Full-size validation with the C copy, all test models, about 10⁹ events. This waits until the
   stage-0 energy runs are done, so it does not disturb them.
2. **Precision study** (`precision.py`, driver ready, smoke-tested): K = 20,000 × 27 configs ×
   5 models on 20 threads. Waits for the CPU, like step 1. Then rerun cost_a.py with the formats
   that pass.
4. Then stage 2: one lane in RTL, out-of-context synthesis, XSIM against `lane_a.exe` traces.
