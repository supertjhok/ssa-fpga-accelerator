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

- **Counts.** Each sampler keeps a replica of the count memory; writes are broadcast to every replica. Job
  j = v·N + i belongs to sampler j mod S, which walks its jobs with (voxel, species) counters and does not
  divide.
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
- **Merge (V·⌈N / min(N, S)⌉ cycles).** x'[v][i] = x[v][i] − Σ_d out_d[v][i] + Σ_d out_{opp d}[nb_d(v)][i]. Each
  bank answers the own-job read on port A and the neighbour read on port B. min(N, S) species are merged per
  cycle: their jobs differ by less than S, so they are in different samplers, and so are their neighbours'
  jobs. The counts are written back per voxel.
- **Measured** (out of context, xc7z045-2, S = 4, 64 voxels, 3 species, 32 tables). 200 MHz met
  (WNS +0.066 ns, fmax 202.7 MHz), 14.1 k LUTs, 9.6 k FFs, 84 BRAM tiles, 40 DSPs, 1.36 W dynamic (vectorless).
  - Per sampler: 3.1–3.8 k LUTs, 2.2 k FFs, 19 RAMB36 + 4 RAMB18, 10 DSPs.
  - The block RAM is mostly the alias tables: 32 tables × 512 entries × 33 bits, one copy per sampler. If 84
    tiles per lane is too many: two samplers can share one copy through its second port (halves it), or NT
    can be cut to the tables a model uses (3 species × 4 neighbour counts + 5 splits = 17).
  - The first placement missed by 0.83 ns. The cause was the job index's division by N on the path to the
    count read; it is now walked with counters.
- **Configuration** (loaded while idle): the neighbour table nb_d(v) by direction (any graph with ≤ 6
  neighbours per voxel and ≤ 64 voxels), the leave-table map (i, m) → t, the split map r → t, the alias
  rows, the table parameters and the job streams. The ZT and SQ tables are ROMs.

## 4. Integration with the lane (after the unit is bit-exact on its own)

- The lane runs R(h) in timeline mode with a window end, flagged to pause, at each step boundary.
- When every slot has paused, the unit runs D(h/2) twice around the step boundary through a port into
  the count memory, and then resumes every slot itself, without the ARM.
- The ARM is only involved where W5 already involves it (division, events, grid records) and when h
  changes, because it rewrites the leave tables.

## 5. Status

| Step | State |
|---|---|
| C model, sizing | done (study/voxel_lane.c) |
| Integer specification (Python), C copy bit-exact | done (4 lattices, 1–3-D, alias and normal paths; tests/test_w6_lattice.py) |
| Accuracy of the specification at ensemble scale | done (§2) |
| diffuse_unit RTL, XSIM bit-exact against the Python specification | done: [stage2/sim_diffuse.py](../stage2/sim_diffuse.py), 5 cases (4³ at 10³ and 10⁵, 5×3, a line of 7, a skewed 4×4×2 with one crowded corner), 2–6 half steps each, counts, every job's RNG state and the draw counts identical, at S = 2, 4 and 8 |
| Out-of-context synthesis (resources, 200 MHz) | done ([stage2/synth_diffuse.tcl](../stage2/synth_diffuse.tcl); §3) |
| Integration with lane_a timeline mode, XSIM | – |
| Image and board check | – |
