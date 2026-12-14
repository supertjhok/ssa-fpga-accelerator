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

## Next

1. Full-size validation with the C copy, all test models, about 10⁹ events. This waits until the
   stage-0 energy runs are done, so it does not disturb them.
2. **Precision study.** Vary W, Mc, the function-unit segments/degree/widths, count width and time
   LSB. Find the smallest formats whose statistics are indistinguishable from the exact SSA at
   about 10⁹ events. Also record the stall and truncation rates per benchmark model.
3. Trim the coefficient widths. All are 44–45 bits now; higher-order terms need far fewer.
   This sets the DSP count per lane.
4. Then stage 2: one lane in RTL, out-of-context synthesis, XSIM against `lane_a.exe` traces.
