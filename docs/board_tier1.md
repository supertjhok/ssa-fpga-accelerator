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
of any run here. The check against hybrid.c's exact thinning measures it rather than assuming it.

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
- no state events, no random draws, no compartment assignments, no rate-law programs (R3 is §6).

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
