# Voxel-slot lane: design (W6, board part; supervisor_scope.md §5 tier 2 items 6–7)

Operator-split RDME on the board. A Design A lane's slots hold the voxels of one trajectory
(slot = voxel, up to 64: a 4³ block). Each Strang step is D(h/2) R(h) D(h/2):

- **R**: every slot runs the base network's exact direct method up to the step boundary. This is W5's
  timeline mode unchanged: the boundary is a window end with the pause flag.
- **D**: a diffusion unit beside the lane moves molecules between the slots' counts.

The C model ([study/voxel_lane.c](../study/voxel_lane.c)) fixed the algorithm and sized it; this document
fixes the integer specification that the RTL implements bit for bit.

## 1. Specification

Python: [stage1/ssa_model/diffuse.py](../stage1/ssa_model/diffuse.py).
C copy: voxel_lane.c in SPEC mode (`VL_SPEC=tables`).
RTL: stage2/rtl/diffuse_unit.sv.

**Half step.** For every voxel v and species i that hops and has n = x[v][i] > 0, with m face neighbours:
1. Leavers: L = BIN(n, leave table of (i, m)), with p = min(m·q_i, 1) and q_i = 1 − exp(−k_i·h).
2. Splits: L is divided among the neighbours in direction order (−a, +a, −b, +b, −c, +c). The first
   m − 1 neighbours each get a sequential binomial with p = 1/(m − u); the last gets the rest.

All flows apply at once: x' = x − outflow + inflow. Absent neighbours (boundaries) are skipped, which
reflects molecules back.

**Random numbers.** Each (voxel, species) job has its own xoroshiro128** stream, held in the diffusion
unit's RNG memory and separate from the lane's reaction streams. Each draw uses one 64-bit output, of
which the top 32 bits are the uniform u.

Because a job's draws depend only on its own stream, jobs can run in any order and interleaving. The
results do not depend on how many samplers there are or how they schedule their work. This is also why
the stream is per job and not per voxel: a voxel's species would otherwise be serial, and with a
20-cycle normal path a sampler could not keep enough draws in flight.

**BIN(n, t).** The table t holds p_fix (p·2³², 33 bits), v_fix (p(1 − p)·2³²), n_norm, and 16 alias rows.
- **n < n_norm** (always when n ≤ 16): sum ALIAS(t, 16) over the full chunks of 16, then ALIAS(t, n mod 16).
  - Each chunk is one draw: col = u >> 27, f = u mod 2²⁷, k = col if f < thr else alias.
  - Row c is Bin(c, p_fix/2³²) as integer masses summing exactly to 2³². The masses are exact
    rationals with largest-remainder rounding, split by Vose's method into 32 columns of 2²⁷.
  - So these draws are exact to 2⁻³² per probability.
- **Otherwise**, one normal draw:
  - z = ZT[j] + ((ZT[j+1] − ZT[j])(2w + 1) >> 17), with j = u >> 22 and w = (u >> 6) mod 2¹⁶.
    ZT holds the inverse normal CDF at the 1,025 bin edges, in units of 2⁻²⁴.
  - σ = SQRT(n·v_fix), in units of 2⁻²⁰. SQRT normalises by an even shift into [2²², 2²⁴), then
    interpolates linearly in a 257-entry table (relative error < 5 × 10⁻⁵ for n·v_fix ≥ 2¹⁶).
  - k = (n·p_fix·2¹² + z·σ + 2⁴³) >> 44, clamped to [0, n].
- n_norm = ⌊μ₀/p⌋ + 1 with μ₀ = 10, so the normal approximation only runs at means above 10.

The ARM builds the tables per species, neighbour count and step length. The split tables (r = 2..6)
are fixed.

**Why chunks.** The sizing model's geometric skips needed the −ln unit and a variable-length loop per
draw. Chunked alias draws are fully pipelined, one table read each, exact, and cost ⌈n/16⌉ draws only
below the normal threshold (at most ⌈10/p⌉/16).

## 2. Accuracy and cycles

Measured with [study/voxel_lane_check.py](../study/voxel_lane_check.py) on the 4³ binding harness (10³ and
10⁵ molecules, k·dt = 0.05, T = 1, 640 half steps; results in study/results/voxel_lane_check.json, rows with
`spec` = 1).
- **Accuracy.** Against exact RSSA on the expanded lattice: two-sample z rms 0.90 (10³) and 0.95 (10⁵).
  Variance errors of 1.2 % and 3.4 % are the splitting's own (spatial_os.c's double-precision sampler: 1.4 %
  and 3.5 %).
- **Cycles.** voxel_lane.c counts cycles as the RTL spends them. Each job costs one LOAD plus one issue
  per draw; jobs are list-scheduled on 24 contexts with one turn per 24 cycles; then the round trip, the
  merge and control. This count is within 3 % of XSIM at S = 2, 4 and 8.

| Samplers S | Cycles per half step (10³ / 10⁵) | Per trajectory and lane at 200 MHz (10³ / 10⁵) |
|---|---|---|
| 1 | 979 / 1,556 | 3.40 / 6.11 ms |
| 2 | 588 / 908 | 2.15 / 4.04 ms |
| 4 | 365 / 578 | 1.43 / 2.98 ms |
| 8 | 279 / 431 | 1.16 / 2.51 ms |

Reactions take 53 k cycles per trajectory at 10³ and 227 k at 10⁵. So at 10⁵, with S ≥ 4, the reaction
phase is the larger part.

For comparison, split_gpu takes 0.39 / 0.74 ms per trajectory and split_cpu with 20 threads 1.06 / 4.4 ms.
At S = 4, an image needs about 4 voxel lanes to tie the GPU and 8 to beat it by about 2×.

## 3. Architecture of the diffusion unit

- **Counts.** Each sampler keeps a replica of the count memory; writes are broadcast to every replica.
- **Jobs.** Only species that hop have jobs. With H of them and r the rank of species i among them, job
  j = v·H + r belongs to sampler j mod S. Each sampler walks its jobs with (voxel, rank) counters and a
  rank → species table, and does not divide. So a 3-species model costs the same on a 16-species lane as
  on a 4-species one (XSIM: within 4 cycles over 257 barriers). The job memories are sized by HM, the
  most species that may hop (4 in the voxel lane). With more, `hop_err` is set and barriers resume without
  diffusing.
- **Draw phase.** Each sampler runs its jobs through C = 24 contexts, issuing round-robin, one issue per
  cycle (a LOAD per job, then one per draw).
  - A context holds one job: its stream, the BIN in progress (count, chunk position, partial sum), the
    leavers L, the remainder and the neighbour index.
  - The draw pipeline (alias: table read and compare; normal: ZT interpolation, SQRT, three
    multiplies) is shorter than C, so a context's result is back before its next turn.
  - At the end of a job its six directional flows are written, one per direction bank (zeros where there
    is no flow), and its stream state is written back.
- **Flow memories.** There are S × 6 banks; bank (s, d) holds the flows towards direction d of sampler s's
  jobs. Each job writes exactly once per bank per half step, so no read-modify-write is needed.
- **Merge (V·⌈H / min(HM, S)⌉ cycles).** x'[v][i] = x[v][i] − Σ_d out_d[v][i] + Σ_d out_{opp d}[nb_d(v)][i] for the
  hopping species; the others are copied. Each bank answers the own-job read on port A and the neighbour
  read on port B. min(HM, S) ranks are merged per cycle: their jobs differ by less than S, so they are in
  different samplers, and so are their neighbours' jobs. The counts are written back per voxel.
- **Alias tables.** One block RAM per pair of samplers: port A takes the configuration writes (only while
  idle) and the even sampler's reads, port B the odd sampler's.
- **Measured, the unit alone** (first version: one table copy per sampler, every species a job; out of
  context, xc7z045-2, S = 4, 64 voxels, 3 species, 32 tables). 200 MHz met (WNS +0.066 ns), 14.1 k LUTs,
  9.6 k FFs, 84 BRAM tiles, 40 DSPs. The first placement missed by 0.83 ns: the job index's division by N
  on the path to the count read, since replaced by counters.
- **Measured, the voxel lane** (§4; lane_a configurable at 16 reactions × 16 species, 64 slots, + the unit
  with S = 4, HM = 4): see §4.
- **Configuration** (loaded while idle): the neighbour table nb_d(v) by direction (any graph with ≤ 6
  neighbours per voxel and ≤ 64 voxels), the leave-table map (i, m) → t, the split map r → t, the alias
  rows, the table parameters and the job streams. The ZT and SQ tables are ROMs.

## 4. Integration with the lane

[stage2/rtl/voxel_lane.sv](../stage2/rtl/voxel_lane.sv) = lane_a + the unit + the barrier logic; reference
[stage1/ssa_model/voxel.py](../stage1/ssa_model/voxel.py).

- **Timeline.** lane_a runs in timeline mode. Window 0 has length 0 and pauses, so the first barrier is
  at t = 0. Window 1 has length h, pauses and wraps to itself (cfg_wrap0 = 1). T_end is a multiple of h,
  so the last barrier is at T_end and each slot's FINAL record carries the diffused counts.
- **Barrier.** Each slot's PAUSE record writes its counts into the unit (these records are not passed
  on). When all K slots have paused, the unit runs one half step at the first and the last barrier
  (Strang: D(h/2) R(h) D(h/2) per step) and two at the others.
- **Resume.** lane_a gained a bulk RESUME (`ra_set`). Every paused slot resumes at its next write-back,
  loading its new counts from the unit's count read port, addressed by the write-back slot. All 64 slots
  resume within one round, without the ARM. The existing per-slot RESUME is unchanged.
- **The ARM** is involved only where W5 already involves it (grid records go out as before) and when h or
  the hop rates change: it rewrites the leave tables between trajectories. One trajectory per lane run:
  the host loads every slot (counts, stream) and the job streams, then runs. Slots beyond the lattice
  hold zeros and no neighbours.
- **Checked** ([stage2/sim_voxel.py](../stage2/sim_voxel.py), XSIM against voxel.py, bit for bit): every
  GRID and FINAL record of every slot (kind, index, time, counts, statistics, absorbed flag), every
  diffusion job's RNG state, and the barrier count.
  - Cases: a 4³ lattice with one crowded corner; 4³ at 10³ and 10⁵ copies with grid records; a line of 7
    with one species that does not hop and 57 empty slots.
  - The full harness (4³, T = 1, h = 2⁻⁸, 257 barriers) at 10³ and 10⁵ copies, on 4- and 16-species
    lanes.
  - Regression: lane_a's own checks still pass (sim.py 64/64 slots; sim_tl.py 4 timeline lanes with
    pauses and resumes).
- **Cycles** (the full harness, 256 steps, S = 4): 234.6 k (10³) and 497.6 k (10⁵) per trajectory. That is
  **1.17 ms and 2.49 ms per trajectory per lane at 200 MHz**, 913 and 1,941 cycles per step. The C model
  (voxel_lane.c, calibrated to the unit) gives 895 and 1,865; the rest is the resume round and waiting
  for the slowest slot at each barrier. At the 320 steps of the GPU harness (dt = 1/320): 1.46 and
  3.11 ms, so 4 voxel lanes tie split_gpu (0.39 / 0.74 ms per trajectory).
- **Implemented out of context** ([stage2/synth_voxel.tcl](../stage2/synth_voxel.tcl); xc7z045-2; lane_a
  16 × 16 × 64 slots + the unit, S = 4, HM = 4, 32 tables): **200 MHz met** (WNS +0.160 ns, fmax
  206.6 MHz). 36.3 k LUTs (16.6 %), 27.9 k FFs, 73.5 BRAM tiles (13.5 %), 93 DSPs; the RAM write check is
  clean.
  - The unit: 16.2 k LUTs, 42 RAMB36 + 12 RAMB18, 40 DSPs.
  - lane_a: 20.1 k LUTs, 12 RAMB36 + 27 RAMB18, 53 DSPs.
  - So 4 voxel lanes take about 66 % of the LUTs and 54 % of the block RAM, and 5 take 83 % and 67 %, before
    the top level's own logic.
- **Timing closure, in steps.**
  - The first joined build missed by 0.64 ns: at 16 species, the merge's species-indexed write was a 16-way
    select, a subtract and a decode in one stage. The merge now has a stage that selects the old count and a
    stage that computes the new one.
  - Then -0.081 ns in the samplers' return stage. The context now keeps rem − acc, so the end of a split
    needs one subtraction.
  - Then -0.049 ns. What the return stage needs from the context alone (neighbour count, the next split
    direction and index, whether it is the last, the leave and split tables) is now computed earlier and
    delayed with the context.
  - Before the compaction, HM and the table sharing, the unit at 16 species took 31.0 k LUTs and 84 tiles.

## 5. Status

| Step | State |
|---|---|
| C model, sizing | done (study/voxel_lane.c) |
| Integer specification (Python), C copy bit-exact | done (4 lattices, 1–3-D, alias and normal paths; tests/test_w6_lattice.py) |
| Accuracy of the specification at ensemble scale | done (§2) |
| diffuse_unit RTL, XSIM bit-exact against the Python specification | done: [stage2/sim_diffuse.py](../stage2/sim_diffuse.py), 5 cases (4³ at 10³ and 10⁵, 5×3, a line of 7, a skewed 4×4×2 with one crowded corner), 2–6 half steps each, counts, every job's RNG state and the draw counts identical, at S = 2, 4 and 8 |
| Out-of-context synthesis (resources, 200 MHz) | done for the unit ([stage2/synth_diffuse.tcl](../stage2/synth_diffuse.tcl); §3) and the voxel lane ([stage2/synth_voxel.tcl](../stage2/synth_voxel.tcl); §4) |
| Integration with lane_a timeline mode, XSIM | done (§4): bit-exact against voxel.py, 6 cases incl. the full T = 1 harness |
| Register bus (lane_slice ops for the unit's configuration), image, board check | – |
