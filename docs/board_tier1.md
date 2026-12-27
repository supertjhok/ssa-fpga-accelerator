# Board tier 1 (W5): timeline mode for the Design A lane

Status: design, 2026-12-18. The plan is [work_plan.md](work_plan.md) W5. This document refines
supervisor_scope.md §5 tier 1.

**Goal.** The board runs, bit-exactly against its C copy:
- **R7:** time courses on an output grid;
- **R2:** growth with deterministic volume laws and division;
- **R4:** time events and piecewise-constant parameters.

Without timeline mode, a slot runs to one lane-wide T_end and emits one record. That mode is kept
unchanged, and every existing check still applies to it.

## 1. What one slot does in timeline mode

Each slot keeps three new pieces of state:
- a **grid clock**: the next grid time g and the sample index k;
- a **window**: the index w, the window's end nb, and its flags (pause, wrap);
- a **paused** bit.

The **stop** of a slot is the earliest of g, nb and T_end. Ties are broken to match hybrid.c, which
applies divisions and time events before it records a grid sample at the same time:

| Condition | Stop kind | Stop time |
|---|---|---|
| nb ≤ g and nb ≤ T | WIN | nb |
| otherwise, g < T | GRID | g |
| otherwise | END | T |

**An event attempt** proceeds as today (propensities, τ, selection). Its outcome:
- **Event:** t + τ < stop and some propensity is nonzero. The update is as today.
- **Crossing:** t + τ ≥ stop, or τ is too large to represent, or every propensity is zero (an
  absorbed state waits for the next stop instead of ending the trajectory). In a crossing:
  - the slot moves to the stop and keeps its counts: t := stop. This is exact for a Markov jump
    process with propensities constant between stops: the waiting time is memoryless;
  - the RNG state becomes the attempt's start state advanced by two draws, the rule a finishing
    trajectory already follows;
  - truncation and gap statistics count as in any attempt (if a propensity was nonzero);
  - then, by stop kind:
    - **GRID:** emit a GRID record (k, counts, t, statistics); g := g + Δ, saturating; k := k + 1.
    - **WIN:** if the window has the pause flag, emit a PAUSE record (with w in the k field) and
      pause the slot. Then the next window is w' = (wrap ? WRAP0 : w + 1), with
      nb := nb + D(w') (saturating) and its flags.
    - **END:** emit a FINAL record at t = T. Then refill as today (counts x0, t = 0, statistics
      cleared, g = G0, k = 0, w = 0, nb = D(0)) or mark the slot done.

A paused slot keeps issuing but changes nothing, until a **RESUME** command reaches it. RESUME can
optionally load new counts first. One crossing costs one issue slot and no event, so several grid
times inside one long waiting time cost one issue each.

**Rate constants per window.** Each reaction has a table of (C, ce) per window, with up to 512
windows. Window w's constants apply while a slot is in window w. Slots move through windows
independently, so there is no barrier between slots. Window 0 is what SET_REACT writes by default,
so the old single-constant lane is the 1-window case.

## 2. What the compiler puts in the windows

The compiler is ssafpga/lane_w5.py, working from the model IR v2.

**Window boundaries** are:
- division times, from the deterministic volume laws;
- time events;
- for each growing compartment, steps of at most ε relative volume change (default 1 %).

**Window constants:**
- c_j(w) = c_j × (1/|w|) ∫_w Π_k V_k(t)^{e_jk} dt × Π_p P_p(w)^{e_jp}. The volume factor is the
  window average, by 8-point Gauss–Legendre.
- Parameters are piecewise constant. Time events that assign a parameter a deterministic value are
  folded in here at compile time.

**Error.** For order 0 with a state-independent rate, the window average gives the exact
integrated hazard. Otherwise the error is second order in the window: about (Δ ln V) × (relative
change of x per window). With ε = 1 % that is of order 10⁻⁴ relative, below the statistical noise
of most runs here. The supervisor [measures it](supervisor_scope.md#87-growing-cells-on-the-direct-lanes-2026-12-27) for every model
rather than assuming it.

**Pause windows.** A window ends with a pause when its boundary is:
- a division (ARM action DIVIDE: binomial(n, ½) by popcount for each species of the compartment,
  replicated species kept, as hybrid.c); or
- a time event that assigns species. The values are computed first, then all assigned (as
  hybrid.c's `fire`), rounded half up and clamped at 0.

The PAUSE record names the window. The ARM looks up its action list, computes the new counts and
sends RESUME with them.

**Periodic schedules.** With one dividing compartment and no time events, the schedule after the
first division repeats. The table then holds the first cycle followed by one periodic cycle, whose
last window wraps to WRAP0. Otherwise windows are absolute in time:
- if there are more than 512, ε is coarsened up to 5 %;
- past that, the model is refused.

**Board-side limits** (the compiler refuses the rest, with the reason):
- mass action of order ≤ 2;
- volume laws constant, exponential or linear (not programs);
- division by threshold;
- time events, with assignments to species or parameters;
- species assignments evaluated by a whitelist evaluator: n c p V t + − × / neg abs floor ceil,
  comparisons, and/or/not, pw. These are IEEE basic operations only, so the ARM and the PC agree
  bit for bit. Parameter assignments must not read species;
- no state events, no random draws, no compartment assignments, no rate-law programs except on the [rate-table images](rational_lane.md): laws of one species count, and many of several (R3, §6).

## 3. Randomness of the ARM actions

Each slot's division bits come from an ARM-side xoroshiro128** stream, seeded from (dseed, global
stream index of the slot) by splitmix64. A slot handles its pauses in its own order, so its
division draws do not depend on the timing of other slots. The set of records a lane produces is
therefore deterministic, as it is now: only the refill order depends on timing, and the C copy's
seq mode reproduces each slot's sequence of trajectories.

The ARM and lane_a.c share one header, [include/ssa_w5.h](../include/ssa_w5.h): seeding, the
binomial, the evaluator and the action interpreter.

## 4. Hardware cost

| Item | Implementation |
|---|---|
| Window constants | one BRAM18 (512 × 36, 27 bits used) per reaction, true dual port: port A reads C at T_HM − 1 (writes while idle), port B reads ce at T_E1 − 1. The slot's w (9 bits) is delayed from issue: one delay line shared by all reactions. The `s` delay into the shift amount carries s + ce instead of s, so ce is read once. |
| Window table dtab | 512 × 66 bits, one BRAM36 |
| Per slot | g 64, k 16, nb 64, w 9, flags 2, stop 64, kind 2, paused 1: LUTRAM, about 300 bits × 64 |
| Stop update | about 6 cycles after write-back: dtab read, saturating adds (g + Δ, nb + D), three 64-bit compares, select, write. The slot's next issue comes K − T_WB ≈ 12 cycles after its write-back, so w is written in time. stop, g and nb are next read near the end of the following pass. |
| RESUME | one pending (slot, flag, counts) register per lane, applied at that slot's next write-back while running |

BRAM18 per lane equals M plus 2: about 80 BRAM36 for each of the three images, which fits beside
the 10G block. LUT: roughly 0.6–0.9 k per lane. This may cost the 98 %-slice 10 × 16 × 16 image a
lane; the build measures it.

## 5. Interfaces

**Register map additions** ([stage2/rtl/ssa_regs.sv](../stage2/rtl/ssa_regs.sv), ID 0x55A0_0004):
- Staging:
  - STG_W 0x033: window index for SET_REACT and SET_WIN;
  - STG_DL/DH 0x034/0x035: D;
  - STG_WF 0x036: {wrap, pause};
  - STG_GL/GH 0x037/0x038: G0;
  - STG_DGL/DGH 0x039/0x03A: Δ;
  - STG_GN 0x03B: the number of grid times (0: none);
  - STG_WRAP 0x03C: WRAP0.
- Commands:
  - SET_REACT now writes window STG_W;
  - op 8 RESUME {flag at 8: load STG_X, slot}: allowed while running;
  - op 9 SET_WIN: dtab[STG_W] ← (STG_WF, STG_D);
  - op 10 SET_GRID: G0, Δ, GN, WRAP0;
  - SET_MODE bit 1 turns on timeline mode; records are then always made (use it with bit 0,
    refill, so they reach the DMA).
- Global register RSP 0x03F (RO), bit l: lane l has a RESUME pending (one at a time per lane;
  a second RESUME while it is set is refused with ERR). RSP is set in the cycle the command is
  taken, so a read right after the command already sees it.
- RESUME's counts are latched when the command is taken; the slot picks them up at its next
  write-back. A RESUME naming a slot that is not paused is dropped there (no effect).
- A configurable lane (CONFIG) reads its constants from the window table in both modes: the old
  mode uses window 0, which SET_REACT with STG_W = 0 writes (host.load_model does).

**Records.** Word 0 is {k at 31:16, lane at 15:12 (DMA), kind at 10:9 (0 FINAL, 1 GRID, 2 PAUSE),
absorbed at 8, slot at 5:0}. The other words are unchanged: counts, t (the stop time in timeline
mode), statistics. Record size and DMA are unchanged.

**ARM drain** ([stage3/arm/ssajob.c](../stage3/arm/ssajob.c) op 10, host.Program.arm_tl_drain,
letter T in ssafpga/net.py). Its words: mask, record words, mode (0 copy, 2 moments), GN, dseed,
the first stream of each of 16 lanes, then the window count with each window's offset into the
action blob (all ones: no actions), then the blob (stage1/ssa_model/lane_a.py `action_blob`, the
same words the C copy's loader builds). Each record goes to one of three places:
- GRID: folded into the moments of grid point k;
- FINAL: folded into the moments of point GN (T); its statistics are counted (events, flags);
- PAUSE: the window's actions on its counts with the slot's division stream
  (w5_dstream(dseed, first[lane] + slot), continued across the slot's trajectories), then RESUME.

A trajectory's records all go to one batch, (64·lane + slot + trajectories the slot finished) mod
batches, so the batches stay independent groups for the jackknife. The job's values per batch are
(GN + 1) × species (job header word 5). Moments that do not fit the mailbox's 20 KB moment area go
to its program area, free once the program is copied to DDR (192 KB; result word 11 says where);
the board engine picks the number of batches (at most 32) so that they fit, and refuses below 8.
The job ends when every lane is done and the ring is empty.

In XSIM, tb_top's op E does the ARM's part: it answers each PAUSE record with RESUME, loading the
counts the C copy's actions give (lane_a.exe `recs` with SSA_RESUMES set prints them after each
pause), so the RTL is checked record by record against the C copy (stage2/sim_tl.py).

**The C copy** ([stage1/c/lane_a.c](../stage1/c/lane_a.c), LANE_A 4 files) gains:
- timeline mode;
- a `recs` output: every record of a slot, in order;
- the ARM actions through ssa_w5.h.

**The Python specification** (stage1/ssa_model/lane_a.py) gains the same behaviour, in
`simulate_tl`.

## 6. Rational laws (R3): cost first

Propensity programs are measured before they are designed into the lane. The measurement is an
out-of-context build of one rational unit: h = x^n / (K^n + x^n), and Michaelis–Menten, with
n ≤ 4. It reuses the lane's 24-bit significand formats and a segmented-polynomial reciprocal.
Its LUT and DSP cost is set against the lane's 0.9 k LUT per reaction slot. The decision follows
from the number: either a few rational slots per lane, or R3 stays on the CPU and GPU.

**Since 2026-12-26** a lane can read laws of one species count, and many laws of several, from [rate tables](rational_lane.md) instead of this unit.

## 7. Checks

1. Python specification ≡ C copy, record for record, on small cases: grid only; windows with
   scales; pause with division; time events.
2. C copy (timeline mode) against hybrid.c's exact mode, statistically, through the w3_check
   harness: moments at every grid time, |bias|/SD. The cases: growth with division (exponential
   and linear), dosing time events, piecewise-constant parameters, and a plain time course. Also
   ε = 1 % against 5 %, to show that the window error is below the noise.
3. XSIM ≡ C copy on every field of every record (sim.py, sim_top.py), with an SV model of the ARM
   actions in the testbench.
4. Board ≡ C copy (hash or moments mode, net_check.py), on all three images; lane count and timing
   reported per image.
5. Old mode: every existing stage-2 and stage-3 check still passes, bit-exact.

## 8. Timeline observables

Each GRID or FINAL record contains one trajectory's joint counts. The ARM evaluates
expressions such as `A * B` on that record before accumulating central moments.
This preserves correlations and allows fractional and negative outputs. A PAUSE record
only triggers actions. As in W5, the host supplies the requested point at zero using
the state before events at zero.

The compiler uses the pause evaluator's arithmetic, comparison, Boolean and piecewise
operations. Constant parameters and fixed volumes fold into the code. Expressions that
read time, varying volumes, event-modified parameters or random draws require another
engine. The voxel ensemble protocol remains separate.

The C mirror uses `LANE_A 5` for models with observables. The server uses op 10 mode 4.
Both append the same word count and program after the actions. The first program word
counts observables. Each expression begins with its operation count, followed by triples
of opcode and the low and high words of a double. The server validates expression lengths,
indices and stack depth before draining. Error 13 indicates invalid observable code and
error 14 indicates a nonfinite value or moment. Jobs without observables keep their
previous format.

For each batch, allocate ten 32-bit words per output per time. Each row starts with
`nsp` counts followed by the observable values in IR order. The record width and the
FPGA image stay unchanged. Only the server and the C mirror need rebuilding for this step.

To check the physical path, build the C mirror with `python -m ssafpga build-c` and
the server with `vitis -s stage3/arm/mk_ssarun.py` in the configured Vitis environment.
On an available board the following command loads the indicated image and checks all
four timeline cases. It compares the ARM moments with the product of the first and
last counts and a signed fractional expression recomputed from the C mirror's records.

```powershell
python stage3/net_tl_check.py --image stage3/build/img_9x16x16_net --program --observables
```

### Physical observable checks

On 2026-12-20 the physical ZC706 ran the command above with each of the existing
9×16×16, 7×24×16 and 5×32×16 direct-lane images. The Cortex-A9 ran a separate
cross-build of `ssajob.elf` v5 from an isolated `SSA_ARM_WORK` directory.
Each image passed the grid, stepped-rate, division and dose cases.

| Image ID | Lanes | Trajectories per moments case | Largest normalized moment gap | Supervisor trajectories | Largest mean gap in SE |
|---|---:|---:|---:|---:|---:|
| `0x55A10910` | 9 | 2,376 | 1.8 × 10⁻¹³ | 36,864 | 1.048 |
| `0x55A10718` | 7 | 1,848 | 1.5 × 10⁻¹³ | 28,672 | 1.216 |
| `0x55A10520` | 5 | 1,320 | 4.2 × 10⁻¹³ | 20,480 | 1.655 |

Copy mode compared the first two lanes of each image with `lane_c`. All 7,680
records per image matched bit for bit, including 768 pauses. Moments mode used
every lane with 200 refills per lane. The verifier replayed the reported trajectory
counts per slot in C, computed each observable from the individual records and
compared the mean and central sums M2 through M4 using the scales in
`stage3/net_tl_check.py`. All event totals matched. The moment threshold was 10⁻⁹.

The separate supervisor check requested only the signed expression and the
product, in reversed order. At zero it checked the original eight A molecules.
An event at zero then set A to 12. Parallel A → B channels have a combined
rate of 0.75 per A, so A at each later time follows Binomial(12, exp(−0.75 t)).
The check enumerated the 13 possible counts for the mean and standard error
of each expression at 0.5, 1, 1.5 and 2. All eight means per image fell within
the six-standard-error threshold. These tests used the existing RTL.
After the checks, the original refined voxel image (`0x55A20410`) and job
server v4 were restored and confirmed over 10G. The v5 test build did not
replace the default server executable.

## 9. Revision 3 direct lanes

The W5b compiler supports one nonnegative affine source per lane and one
count threshold. The reaction may add molecules and cannot consume them.
It may coexist with ordinary mass action. For a rate a + bt on [0,T], the
compiler assigns the smaller endpoint to a constant channel when positive.
The other channel proposes at |b|T. Both channels have the original
stoichiometry. The extra channel counts toward the 16, 24 or 32 reaction
limit. Constant rates need only one channel.

For a proposal on the ramp channel, selection uses the upper 48 bits of
the second random word. Its lower 16 bits u determine the acceptance test.
An increasing ramp accepts when `t_int << 17 >= (2u + 1) * T_int`; a
decreasing ramp uses the complementary comparison. A rejected proposal
advances time and the random stream without changing counts, firing totals
or the trigger. The midpoint rule rounds the acceptance probability to the
nearest multiple of 1/65,536. It is a finite-precision implementation of
thinning. This probability resolution alone gives no bound on moment error.

The trigger compares one integer count against a 17-bit cut, either below
or at least. The compiler handles strict comparisons and fixed SBML unit
conversions by finding the first change in the original monotone predicate.
It applies the initial edge at zero according to `initialValue`, after the
initial sample. Only a false-to-true transition across an accepted reaction
pauses the slot. The record includes the new time, counts and event total.
The ARM evaluates simultaneous species assignments against those counts.
The grid and current window stay in place across resume. Thresholds exclude
other events, division, changing assignment inputs and random draws. A model
outside this subset remains eligible for the general engines as applicable.

The host loads both options with `OP_SET_GRID`. Unused upper bits are zero.

| Register | Bits | Meaning |
|---|---|---|
| `A_STG_GN` | 22, 21, 20–16 | Ramp enable, falling, reaction index |
| `A_STG_WRAP` | 31, 30, 29–26, 25–9 | Trigger enable, below, species index, cut |
| PAUSE index | 512 | Threshold action after window indices 0 through 511 |

The C mirror uses `LANE_A 6` for these options. The host pads the ARM action
offsets through entry 512 for a trigger. The image ID is `0x55A3LLMM`, with
hexadecimal lane count LL and reaction capacity MM. The supervisor checks
`image_id.txt` and the live UDP response. Revision 1 direct images are still
usable for earlier cases, and revision 2 voxel lanes disable both options.
The trigger and ramp bits never go to a legacy image through the supervisor.

### Simulation and implementation checks

On 2026-12-20, `tests/test_w5b_dynamics.py` ran 20,000 paths per engine
and case at seed 73. At times 0, 0.5, 1, 1.5 and 2 the reference count is
Poisson with mean at + bt²/2. Resetting at five replaces the count by its
remainder modulo five. The comparison uses X and X² and their analytic
standard errors. `rssa_cpu` runs `hybrid.c` with the fast set disabled.

| Source | Largest lane gap (SE) | Largest RSSA gap (SE) | Largest lane–RSSA gap (combined SE) |
|---|---:|---:|---:|
| 2 + 3t | 1.749 | 1.166 | 1.728 |
| 6 − 3t | 0.924 | 0.742 | 1.039 |
| 2 + 3t, reset at five | 1.462 | 1.690 | 1.888 |

Repeat the register-bus comparison in a Vivado shell for M = 16, 24 and 32.

```powershell
python stage2/sim_tl.py --size 16 16 case:edge case:threshold case:below case:rise case:fall --refill 4
```

For each M, five lanes each completed 68 trajectories. XSIM matched all
3,616 C records, including 1,168 pauses and 9,653 accepted reactions. The
edge case uses the last reaction, species 15, cut 65,537 and simultaneous
assignments. A separate 16×16 run mixing thresholds, both ramps and the
scheduled dose case matched 23,783 accepted reactions in 52,881 cycles.

Vivado 2026.1 routed one configurable 16×16 `lane_a` out of context on
xc7z045ffg900-2 at a 5 ns constraint. Setup slack was +0.254 ns and hold
slack +0.057 ns. The lane used 21,087 LUTs, 17,076 registers, 21.5 block RAM
tiles and 57 DSPs. Full-image routing also includes the lane wrappers, DMA,
PS interfaces and 10G logic.

### Full revision 3 builds

Vivado 2026.1 produced the following routed 10G images at 200 MHz on
2026-12-20. Each lane has 16 species and 64 slots. Both slack columns
are in nanoseconds. These are whole-design resource counts.

| Image ID | Lanes | Reactions per lane | Setup | Hold | LUTs | Block RAM tiles | DSPs |
|---|---:|---:|---:|---:|---:|---:|---:|
| `0x55A30810` | 8 | 16 | +0.075 | +0.029 | 182,523 | 312 | 456 |
| `0x55A30618` | 6 | 24 | +0.063 | +0.024 | 181,966 | 278 | 438 |
| `0x55A30520` | 5 | 32 | +0.067 | +0.051 | 185,782 | 265 | 445 |

The nine-lane 16-reaction design needed 123 more slices than were
available during detail placement. The seven-lane 24-reaction design
needed 1,870 more. Both failed with Vivado Place 30-487. Reducing each
array by one lane preserved the clock target. For workloads that can use
the earlier images the supervisor still prefers the installed 9/7/5
arrays. For revision 3 it reads the compatible geometry and uses it for
stream allocation and throughput estimates.

The [stage 3 commands](../stage3/README.md#direct-lane-ramps-count-thresholds-and-observables-w5b)
build and check an image. Substitute each pair of lane count and reaction
capacity above in the directory name and Tcl arguments. The local images
are in `stage3/build/img_LxMx16_w5b_net`. The generated bitstreams and
tool reports are ignored by Git.

### Physical revision 3 checks

On 2026-12-20 the ZC706 ran `stage3/net_tl_check.py --program --w5b --observables`
with each of the three images and an isolated build of `ssajob.elf` v5.
All 27 cases passed. See the [case results](../stage3/results_w5b.json)
for per-case counts, timing and normalized differences.

| Lanes × reactions | Paths per moments case | Largest normalized gap | Supervisor paths | Largest supervisor mean gap (SE) |
|---|---:|---:|---:|---:|
| 8 × 16 | 2,112 | 8.0 × 10⁻¹² | 32,768 | 1.405 |
| 6 × 24 | 1,584 | 5.0 × 10⁻¹¹ | 24,576 | 0.704 |
| 5 × 32 | 1,320 | 8.4 × 10⁻¹² | 20,480 | 0.948 |

Copy mode compared two lanes per image against the C mirror. All 14,533
records per image matched bit for bit, including 3,013 pauses. The nine
cases covered the existing grid, windows, division and dose paths plus
both ramp directions, both threshold directions and the high-bit case.
Moments mode used all lanes with 200 refills per lane. Every event total
matched the replay. The supervisor separately ran the 2 + 3t source with
reset at five, placing the ramp on the last physical channel. It checked
the means of X and X² at four positive times against Poisson modulo five,
and the initial sample at zero.

The first 5 × 32 high-bit run matched the raw records but missed the
10⁻⁹ check for M3 with a normalized gap of 1.175 × 10⁻⁹. A product near
2³² had little spread. The ARM now carries the rounding residual of each
running mean into the next update. The checker translates each column by
a nearby integer before computing the reference central sums and merging
the board batches. The same check then measured 8.4 × 10⁻¹². The acceptance
threshold stayed at 10⁻⁹. The original voxel image `0x55A20410` and v4
server were restored and verified over 10G after testing. The v5 executable
remains separate from the default workspace.
