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
- **In the board image** (stage3, 4 voxel lanes at 16 × 16 × 64 slots, S = 4, HM = 4, 32 tables; xc7z045-2,
  placed and routed): **200 MHz met** (WNS +0.036 ns, WHS +0.021 ns).
  - Per voxel lane: 39.4 k LUTs (6.9 k of them LUT RAM), 29.8 k FFs, 78.5 BRAM tiles, 93 DSPs.
  - The whole image: 162.1 k LUTs (74 %), 128.6 k FFs (29 %), 345 BRAM tiles (63 %), 372 DSPs (41 %).
  - So 4 voxel lanes fit the xc7z045 with the top level's own logic, and 5 would not (about 92 % of the LUTs).
  - Earlier out-of-context figures (36.3 k LUTs and 73.5 tiles per lane, WNS +0.160 ns) are void: they were
    of a netlist from which synthesis had removed the samplers' tables (§4.2).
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

### 4.1 Register bus

Voxel lanes sit in ssa_top like any other lane ([stage2/rtl/lane_slice.sv](../stage2/rtl/lane_slice.sv) with
`VOXEL`; ssa_top's `VXMASK` parameter names them; GEOM2 bits 31:16 report it). The map
([stage2/rtl/ssa_regs.sv](../stage2/rtl/ssa_regs.sv)) gains:

- STG_V (0x0A0–0x0A3): one diffusion table entry, 128 bits.
- VX_CFG (op 11) `{target, addr}`: writes it into one of the unit's tables (neighbours, leave map, split map,
  table parameters, alias entries, job RNG states).
- VX_SET (op 12): voxel mode, the hop mask and the barriers per trajectory.
- Reads: VX_ST (barriers, the too-many-species flag), VX_DCYC and VX_DRAWS (this trajectory), and VX_R,
  the RNG state of the job named by VX_RA.

Everything else is W5's interface: load_timeline, LOAD_SLOT, the record DMA. host.py has `load_voxel`
(STG_V words are rewritten only when they change), `load_slot_states` and `read_voxel`. A configuration
on a 4³ lattice with 3 hopping species is 8,994 table entries and 13,904 bus operations. 8,704 of the
entries are alias tables (17 tables), which depend only on h and the hop rates. Lanes that share them
could take them in one broadcast with SEL; load_voxel does not do that yet.

Checks:
- [stage2/sim_vtop.py](../stage2/sim_vtop.py) runs sim_voxel's cases through ssa_top's bus as the ARM
  will. host.py writes the program; tb_top replays it; records come back through the record DMA ring.
  Every GRID and FINAL record of every slot, every job's RNG state and the barrier count are bit-exact
  against voxel.py:
  - 3 voxel lanes at 4 × 4 (corner, 10³ with grid records, the line of 7);
  - 4 voxel lanes at 16 × 16, the board image's configuration (corner, 10³, 10⁵, line of 7, all at once).
- Voxel lanes are a drop-in for lane_a: sim_top.py with `--vxmask` runs the same lanes as voxel lanes in
  their plain mode. All slots pass, in the same cycle count (2,747). With refill and the record DMA they
  pass too.
- Regression: sim_top.py without voxel lanes and sim_tl.py (4 timeline lanes, refill 4) pass.

### 4.2 Two synthesis faults, found on the board

The RTL was bit-exact in XSIM at every level, but the first board images were not. Both causes were Vivado
2026.1 mis-synthesizing correct RTL. Neither shows in RTL simulation, timing or utilisation, so each now
has a guard.

1. **A table read folded away (the first image: no draws at all).**
   - Fault: the samplers' leave and split table reads (lmap, smap) were asynchronous and fed a dly line.
     Vivado folded the line's first stage into a block RAM output register. Constant propagation then
     removed the whole cone ("Synth 8-13374 Removed Unreachable instance ... containing BRAMs"), so every
     LOAD ended without drawing.
   - Located by: the board's cycle count matched an XSIM run with the neighbour table zeroed. The image
     lacked the samplers' tables. Synthesizing dsampler alone (minutes) reproduced it.
   - Fix: the table reads now have a register of their own, then a delay one stage shorter.
   - Guard: [stage2/check_sampler_synth.tcl](../stage2/check_sampler_synth.tcl), run after synthesis in
     every flow (image, voxel lane, unit, top). It fails the build if a sampler lost one of its memories.
2. **A wide product's pipeline misaligned (the second image: normal-path draws wrong).**
   - Fault: n · v_fix (18 × 33 bits) is a cascade of two DSPs. Vivado absorbed the operand register vf3,
     which lies outside mulp, into the high DSP only. The two partial products then met a cycle apart.
   - Effect: alias-path diffusion was bit-exact on the board in all 4 lanes. Every normal-path draw (counts
     of a few hundred and more) was wrong.
   - Located at gate level: sim_diffuse.py `--netlist` runs tb_diffuse against the unit's funcsim netlist
     at the image's parameters (S = 4, 16 species, HM = 4) in minutes. Tracing sampler 0 against the RTL,
     cycle by cycle, put the first difference in s2 = n · v_fix.
   - Fix: mulp is `keep_hierarchy`. Only its own registers fill the DSPs.
   - Guard: the gate-level run, bit-exact for the 64-voxel cases at the image parameters.
   - Gate-level traps:
     - Pass the adapter its parameters: left at their defaults, 13 of the netlist's 16 hop bits floated.
     - Wait out glbl's 100 ns GSR before configuring.
     - The XSIM BASIC licence caps a design at 50 k instances: the unit fits, the voxel lane does not.

## 5. Time-varying volumes (R2): growth and division

A growing compartment changes both operators. The reactions take it as W5 does (volume windows of 1 %,
window-averaged constants; bimolecular constants scale as 1/V). The hops scale as
k_s(t) = k_s (V(t)/V0)^(−2/D) (compiler/lattice.py). [ssafpga/lane_vx.py](../ssafpga/lane_vx.py) compiles a
lattice IR model onto one voxel lane, with no change to the diffusion unit's tables:

- **Barriers at equal steps of τ.** With τ(t) = ∫₀ᵗ (V/V0)^(−2/D) ds, every half step of a step from τ to
  τ + h0 has hop exposure k_s h0 / 2. So the leave tables q_s = 1 − exp(−k_s h0 / 2) are exact over the
  interval and stay fixed. The barrier times are τ⁻¹(j h0), in closed form:
  - exponential law: τ = −expm1(−a r t)/(a r), with a = 2/D;
  - linear law: τ = V0/(r b)·((1 + r t/V0)^b − 1), with b = 1 − a (a logarithm at D = 2).

  The steps are as many as k_max τ(T) / k dt needs. Strang splitting in τ, so the reactions run in t
  between the same barriers.
- **Division** partitions every voxel's counts of the species that are not kept, binomially, and follows
  one daughter. The volume law is deterministic, so every slot reaches a division at the same time. The
  division is a barrier of its own kind:
  - a table of 3 bits per window ({division, half steps}, written by VX_CFG target 6) says what the
    barrier at that window's end runs;
  - a division barrier runs no half step; it runs the unit's **thin pass**: per voxel and divided species,
    L = BIN(n, 1/2) from a fixed table at the leave map's entry {i, 1, 1}, then x −= L, with no split and
    no inflow;
  - the divided species go in masks of at most HM (up to 4 passes, VX_SET's STG_V[64 + 16 k]);
  - the pass is the half step's datapath with the neighbour vector forced to one and the inflows gated
    off; its jobs draw from the same RNG memory (job v H + r of the pass).

  τ stays continuous across a division: the volume, and so the hop rate, jumps, and the barriers keep
  their equal τ steps. The step that holds a division is split at it; that is first order once per cell
  cycle.

Results (2026-12-19):
- XSIM through ssa_top and on the board (image rebuilt with the thin pass: same ID, WNS +0.048 ns, WHS +0.035 ns,
  160.2 k LUTs, 347 BRAM tiles, 372 DSPs): bit-exact against voxel.py on grow1e3, grow1e5, growlin, divide,
  dividelin and the four earlier cases. Every record, every job's RNG
  state, every barrier.
- Ensemble accuracy against exact RSSA: [study/w6_growth_check.py](../study/w6_growth_check.py) (table below).

z rms of the means at T (|z| of voxel-species with mean > 1; about 1 means no bias at these ensemble sizes).
The control is the same lane jobs with the growth left out of the hops (barriers equal in t).

| Case | Lattice, law | Lane spec | split_cpu (k dt 0.05) | Control | Constant-volume twin (lane / split_cpu) |
|---|---|---:|---:|---:|---:|
| exp1e3 | 4³, 10³ copies, exponential, V × 2 | 1.08 | 0.94 | 1.04 | 1.09 / 0.97 |
| exp1e5 | 4³, 10⁵ copies, exponential | 0.96 | 0.96 | 0.95 | 1.08 / 1.01 |
| lin2d | 8×8, all in voxel 0, linear, V × 3 | 23.9 | 24.4 | 218 | 17.4 / 17.4 |
| div1e3 | exp1e3 dividing at V = 1.5, C kept | 0.95 | 1.03 | 1.08 | 1.09 / 0.97 |
| div2d | lin2d dividing twice, all partitioned | 8.09 | 8.14 | 58.4 | 14.7 / 14.9 |

- The lane equals split_cpu (the CPU splitting on the same IR) in every row.
- The large z of the crowded starts is the splitting's own error at k dt 0.05. The constant-volume twins
  show it too.
- Only the crowded starts can see the hop scaling. A uniform start has nothing to diffuse, so the control
  passes there.

Not on the lane (refused by lane_vx): species assignments by events (the lane's pauses are its
barriers), state events, volume laws given as programs, rate-law programs (R3 stays on the CPU and GPU by
decision), `where`, `moves`, species outside the lattice, and more than 64 voxels.

## 6. Ensembles on the board, and the W6 exit test

A lane's 64 slots are the voxels of one trajectory, so a lane runs an ensemble one trajectory after
another. The ARM job server of the 10G images does the looping ([stage3/arm/ssajob.c](../stage3/arm/ssajob.c)
op 11; PC side [ssafpga/board_vx.py](../ssafpga/board_vx.py)):

- **Once per model** (a set-up job, split to fit the 256 KiB mailbox): the timeline, the unit's tables and
  the barrier kinds, broadcast to every lane. Lanes keep them across jobs.
- **Per job:** the diffusion and thin-pass jobs' RNG states, a stream range of their own per lane
  (`dstream_state(seed ^ JTAG, 1024 f + j)`, f the lane's first trajectory), and op 11.
- **Per trajectory, on the ARM:** load every slot's counts, run, drain the record DMA (records copied, or
  folded into moments per grid time, voxel and species, one jackknife batch per trajectory), stop, and check
  the lane's barrier count and error flag.
  - At a job's first trajectory each lane's slots are loaded one lane at a time, with seeded RNG states
    (`w5_dstream(seed, 64 f + k)`, as the W5 division streams).
  - After that the counts go to every lane at once (SEL = all lanes), and LOAD_SLOT keeps each slot's RNG
    (command bit 8; lane_a skips the RNG write). In timeline mode a finished slot's RNG memory holds the
    state after its last draw, so its stream simply carries on, as the jobs' RNGs do.
  - That is about 64 bus writes per trajectory round, against about 2,000 when every slot got a fresh state
    (the first version, below).
- The image: `img_vx4x16x16_net`, the 4 voxel lanes plus the 10G block (stage3/README.md).
- Checked in XSIM before the board ([stage2/sim_vens.py](../stage2/sim_vens.py)): op 11's loop written out as
  bus operations, 2 lanes × 2 trajectories. Every record is bit-exact against the reference with carried-on
  streams on a growing and a dividing lattice.

**Bit-exact check** ([stage3/net_vx_check.py](../stage3/net_vx_check.py), 4 lanes, against voxel.py run
trajectory by trajectory with the same streams; results in stage3/results_vx_ensemble.json; the kept-RNG
image, job server version 4; the first version passed the same checks):

| Case | Copy job: every GRID and FINAL record of every slot | Moment job (24 trajectories per lane) |
|---|---|---|
| 4³ harness, 10³ copies (321 barriers) | 3 trajectories per lane, all equal; barriers all there | equal to 1.8·10⁻¹³; events 79,583 = 79,583 |
| 4³, exponential growth, two divisions (grid of 4) | 2 per lane, all equal | equal to 1.0·10⁻¹³; events equal |
| 8×8, linear growth, crowded voxel (grid of 4) | 2 per lane, all equal | equal to 1.3·10⁻¹³; events equal |

**The W6 exit test** ([study/w6_board_check.py](../study/w6_board_check.py) → study/w6_board_check.jsonl): the
split harness of study/w6_check.py (A + B ⇌ C on 4³ voxels, T = 1, k dt = 0.05, so 320 Strang steps on every
engine) at the same trajectory counts. Exact reference: rssa_cpu (8,000 / 800 trajectories). Accuracy: |z| of
the means over 192 values, median relative variance error. Time: the engines' own compute timers (the board:
the ARM's job, set-up excluded). Energy: each device's own meter, gross and net of its idle.

| 10³ copies, 16,000 trajectories | z rms | var err | ms / trajectory | mJ / trajectory gross (net) | meter |
|---|---|---|---|---|---|
| split_cpu (20 threads) | 0.97 | 0.014 | 1.07 | 140 (122) | CPU package (RAPL) |
| split_gpu (RTX 4060 Ti) | 0.98 | 0.013 | 0.39 | 25.4 (23.9) | GPU board (NVML) |
| board_vx (4 voxel lanes) | 1.02 | 0.015 | 0.51 | 3.9 (1.1) | PL rails (UCD) |

| 10⁵ copies, 8,000 trajectories | z rms | var err | ms / trajectory | mJ / trajectory gross (net) | meter |
|---|---|---|---|---|---|
| split_cpu | 0.96 | 0.033 | 4.44 | 476 (403) | CPU package |
| split_gpu | 0.93 | 0.035 | 0.74 | 49.4 (46.4) | GPU board |
| board_vx | 0.95 | 0.033 | 0.89 | 7.1 (2.2) | PL rails |

The tables above are the first version, where the ARM reloaded every slot's RNG between trajectories. With
the kept RNG (the rerun below), the board matches the GPU's speed.

| Rerun, kept RNG (all engines again) | z rms | var err | ms / trajectory | mJ / trajectory gross (net) |
|---|---|---|---|---|
| 10³: split_cpu | 0.97 | 0.014 | 1.21 | 151 (115) |
| 10³: split_gpu | 0.98 | 0.013 | 0.41 | 28.2 (23.9) |
| 10³: board_vx | 1.03 | 0.013 | **0.40** | **3.3 (1.2)** |
| 10⁵: split_cpu | 0.96 | 0.033 | 5.00 | 496 (348) |
| 10⁵: split_gpu | 0.93 | 0.035 | 0.76 | 52.6 (44.6) |
| 10⁵: board_vx | 0.95 | 0.035 | **0.78** | **6.5 (2.3)** |

- **The PC was busier during the rerun** (CPU package idle 29.5 W, against 16.4 W in the first run). The CPU's
  and GPU's times are 4–13 % above the first run's. The board's times do not depend on the PC.
- All three engines have the same accuracy: they run the same splitting.
- **The exit criterion holds:** the GPU and the board both beat the CPU. In the rerun the board is 3.0× and
  6.4× faster than split_cpu (2.1× and 5.0× against the first run's CPU figures), and uses 45× and 77× less
  energy gross.
- **Against the GPU:** level in speed (0.40 against 0.41 ms at 10³, 0.78 against 0.76 at 10⁵). The board uses
  8.5× and 8.1× less energy gross, about 20× net. The PL draws 8.3 W running and 5.4 W idle.
- **Caveat on the board's energy:** the PS rails (ARM cores, PS DDR) have no meter, so these figures leave them out.
  At the board's 12 V input (2026-12-24) the board uses 3.1 to 3.3× less energy than the GPU's energy above idle:
  6.5 and 12.8 mJ per trajectory. See [board_energy.md](board_energy.md).
- **Where the board's time goes.** In the first version: 2.04 / 3.57 ms per trajectory per lane, against the
  PL's own 1.46 / 3.11 ms (XSIM, §4). The rest, about 0.5 ms per trajectory round, was the ARM reloading
  4 lanes × 64 slots (counts and four RNG words each, about 2,000 bus writes) while every lane waited.
  - With the kept RNG and the counts broadcast: 1.60 / 3.13 ms per lane, so 0.14 / 0.02 ms per round is left
    for the reload and the drain.
  - Beyond this, the speed comes from the lanes themselves: more samplers, or more voxel lanes in a larger
    device.

**The supervisor's route** (engines.BoardVx, `board_vx`, device "board"):
- **What it takes:** IR lattices that lane_vx compiles: mass action, growth, division, time events that
  change parameters, grids that fit the job server's moment memory (≥ 8 batches).
- **What it refuses:** observables (it reports voxel counts) and whatever lane_vx refuses.
- **How it runs:** it loads the image when the plan picks it. It is piloted when the image already serves,
  and is otherwise costed from the lanes' cycles. It is an approximate engine with split_cpu's bias prior.
- **Checked end to end** on the harness at 10³ copies, 8,000 trajectories, with an accuracy limit of 0.1:
  - The planner offered "board_vx, then check on rssa_cpu" (14.3 s), behind exact rssa_cpu alone (10.3 s).
    At this size the exact check costs as much as the run.
  - Forced, the plan ran two board chunks of 3,972 trajectories, 2.0 s each, and passed the bias check
    against rssa_cpu.

## 7. Status

| Step | State |
|---|---|
| C model, sizing | done (study/voxel_lane.c) |
| Integer specification (Python), C copy bit-exact | done (4 lattices, 1–3-D, alias and normal paths; tests/test_w6_lattice.py) |
| Accuracy of the specification at ensemble scale | done (§2) |
| diffuse_unit RTL, XSIM bit-exact against the Python specification | done: [stage2/sim_diffuse.py](../stage2/sim_diffuse.py), 5 cases (4³ at 10³ and 10⁵, 5×3, a line of 7, a skewed 4×4×2 with one crowded corner), 2–6 half steps each, counts, every job's RNG state and the draw counts identical, at S = 2, 4 and 8 |
| Out-of-context synthesis (resources, 200 MHz) | done for the unit ([stage2/synth_diffuse.tcl](../stage2/synth_diffuse.tcl); §3) and the voxel lane ([stage2/synth_voxel.tcl](../stage2/synth_voxel.tcl); §4) |
| Integration with lane_a timeline mode, XSIM | done (§4): bit-exact against voxel.py, 6 cases incl. the full T = 1 harness |
| Register bus (lane_slice ops for the unit's configuration), XSIM through ssa_top | done (§4.1): 4 voxel lanes at 16 × 16 bit-exact through the bus and the record DMA |
| Board image (4 voxel lanes) and board check | done (§4, §4.2): image 0x55A10410, 200 MHz; [stage3/run_vboard.py](../stage3/run_vboard.py) bit-exact on all 4 lanes against voxel.py (corner, 10³, 10⁵, line of 7: every record, every job's RNG state, every barrier), and on the cases that exposed the two synthesis faults (a crowded corner over one step, 33 and 40 copies per voxel); 0.54 ms of PL time for the 4 trajectories |
| R2 on the lattice: growth (lane_vx, no RTL change) | done (§5): bit-exact in XSIM through ssa_top and on the board; accuracy at split_cpu's on 3 cases |
| R2 on the lattice: division (the unit's thin pass, barrier kinds) | done (§5): RTL, XSIM, image rebuilt (WNS +0.048 ns, 160.2 k LUTs), bit-exact on the board (divide, dividelin); accuracy at split_cpu's on 2 cases |
| R3 rational laws on the lattice | not on the board, by decision (CPU and GPU) |
| Ensembles on the board (10G image, ARM loop op 11) | done (§6): img_vx4x16x16_net (200 MHz, WNS +0.001 ns, 169.6 k LUTs, 414 BRAM tiles, with the kept-RNG load); bit-exact on 3 cases, records and moments |
| W6 exit test (accuracy, time, energy against split_cpu / split_gpu) | done (§6): same accuracy; the board level with split_gpu in speed and 3.0–6.4× split_cpu's; 8.1–8.5× less energy than the GPU (PL rails, gross) |
| The supervisor's board route for lattices | done (§6): engines.BoardVx, planned and run end to end with its bias check |
| Per-trajectory reload on the ARM | done (§6): LOAD_SLOT keeps the RNG (bit 8), counts broadcast; ~0.5 → 0.02–0.14 ms per round; XSIM (sim_vens.py) and board bit-exact |

## 8. Startup refinement

The voxel compiler accepts `compile_vx(ir, T, levels=6)`. In integrated diffusion time τ,
the original first interval of width h₀ becomes seven intervals with widths
h₀ × (1, 1, 2, 4, 8, 16, 32) / 64. Subsequent diffusion barriers and the output grid
stay in place. Every voxel follows the same schedule. With level zero the original
barrier words remain valid.

### Implementation

At a step change the first pass closes the preceding interval and the second opens
the following interval. A single probability for both passes would give the wrong
exposure. Each pass selects a bank b for its own half step of width h₀ / 2^(b+1).
The compiler calculates each per-face probability as −expm1(−k h₀ / 2^(b+1)).
The supervisor's [startup heuristic](python_api.md#refining-the-first-cpu-cuda-or-fpga-splitting-step)
can select the number of levels, or the caller can supply it explicitly.

| Configuration | Encoding |
|---|---|
| `VX_WK` word at window w | Bits 1–0 give the half-step count, bit 2 enables division, bits 5–3 select the first bank, bits 8–6 the second |
| `VX_LM` address | 256 × bank + 16 × species + face count |
| Division | Always reads bank zero at 16 × species + 9, even after a nonzero bank |
| Table sharing | Entries with the same fixed-point probability and normal cutover share a table |

The maximum is seven cuts, subject to 32 shared tables and 512 timeline windows.
Division-only pauses consume no half steps. Refused schedules remain visible in
the supervisor's exclusions. The 10G image ID is `0x55A20410` for the four-lane
build. The supervisor accepts `0x55A10410` only at level zero. A successful
[build](../stage3/README.md) writes `image_id.txt` next to the bitstream. The
preferred directory for the banked image is `stage3/build/img_vx4x16x16_refined_net`.
The host checks the live ID before loading a refined model.

### Verification

* `python stage2/sim_vtop.py refine corner --size 16 16` ran both lanes through
  the bus and DMA in XSIM. The refined 8×8 growth and division case matched
  all 192 records and every job's final RNG state with 19 barriers, 4,355 draws
  and 65,857 diffusion cycles. The legacy corner case matched all 64 records,
  RNG states and 17 barriers.
* `python stage2/sim_vens.py refine_short --ntraj 2` matched all records and
  barrier counts for two lanes running two consecutive trajectories each.
  Two divisions coincide with changes of bank. One division occurs on its own.
* Vivado 2026.1 routed one 16×16 lane out of context for xc7z045ffg900-2
  with `synth_voxel.tcl -tclargs 5 impl 4 24 32`. The four samplers passed
  the memory checks. The lane used 39,544 LUTs, 29,687 registers, 75 BRAM
  tiles and 93 DSPs. Setup and hold slack were +0.078 and +0.037 ns.
  This constrains internal paths only. Top-level I/O and clock skew require
  the integrated image.
* The four-lane 10G build for the ZC706 met the 200 MHz PL clock after
  post-route physical optimization. Final setup and hold slack were +0.006
  and +0.026 ns with zero failing endpoints. All 270,664 routable nets
  were fully routed and all four bus-skew constraints passed. All 16 samplers
  passed the memory checks. Utilization was 169,534 LUTs, 136,142 registers, 414 BRAM
  tiles and 372 DSPs. The timing margin is small. Check each new build.

### Integer model accuracy at matched barrier count

The growing 8×8 `lin2d` benchmark starts with 6,400 A and 6,400 B in one corner.
The endpoints were the means and variances of A, B and C in that voxel at T = 0.5.
Each schedule used the same seeds, 8,192 integer-specification trajectories,
16,384 independent exact RSSA references and 51 barriers. The tolerance was 0.20.
The values below are maxima across the three species. The upper bounds include
the approximate simultaneous interval radius over the six comparisons per schedule.

| Schedule | Mean gap in reference SDs | Mean upper bound | Relative variance gap | Variance upper bound | Decision |
|---|---:|---:|---:|---:|---|
| Uniform, k dt = 0.044 | 3.0961 | 3.1439 | 0.2334 | 0.2883 | Fail |
| Six startup cuts, k dt = 0.05 | 0.0757 | 0.1238 | 0.0175 | 0.0846 | Pass |

```text
python study/w6_refinement.py --n 8192 --nref 16384 --workers 16 --seed 912 --levels 0 --kdt .044
python study/w6_refinement.py --n 8192 --nref 16384 --workers 16 --seed 912 --levels 6
```

The comparison fixes the number of passes. Cycle counts can vary with the
population and probability in each pass. The pass covers only these terminal
corner statistics in the integer model.

### Physical ZC706 verification

On 2026-12-20 the ZC706 was programmed over JTAG with the four-lane 200 MHz
image. The 10G interface reported `0x55A20410`, geometry 4 × 16 × 16 and
ARM job server version 4. Loading the image and starting the server took
97.16 s once. The following job times exclude that startup.

**Implementation checks.** The [board log](../stage3/results_vx_refinement.json)
compares every copied GRID and FINAL record with the integer model using the
same random streams. A second run checked the ARM's counts, means and central
sums M2 through M4 in batches of trajectories. All three cases passed on every
lane and slot, with the expected barriers and final counts, zero flagged records
and exact event totals. The table reports the maximum absolute moment difference
divided by max(1, |reference|).

| Case | Levels | Barriers | Copied records | Moment input records | Events in moment run | Max scaled error |
|---|---:|---:|---:|---:|---:|---:|
| `refine` | 6 | 19 | 2,304 | 18,432 | 666,225 | 9.07 × 10⁻¹³ |
| `refine_short` | 3 | 6 | 768 | 6,144 | 1,273 | 4.08 × 10⁻¹⁴ |
| `growlin` | 0 | 12 | 2,048 | 24,576 | 704,588 | 1.35 × 10⁻¹³ |

The short case exercises division during a change of diffusion bank.
The final case checks the original uniform schedule on the same image.
Each moment job ran 24 trajectories per lane. Copy jobs ran three per lane
for the refined cases and two for `growlin` to fit the mailbox.

**Statistical check.** The [hardware comparison](../stage3/results_vx_lin2d.jsonl)
repeated the 51-barrier `lin2d` experiment with fresh seeds, 8,192 trajectories
per schedule on the board and 16,384 exact CPU RSSA references. Both schedules
used board seed 1902 and reference seed 1901. Each decision covers the means
and variances of A@0, B@0 and C@0 at T = 0.5. The supervisor used approximate
simultaneous intervals over these six comparisons with a 0.20 tolerance.

| Board schedule | Mean gap in reference SDs | Mean upper bound | Relative variance gap | Variance upper bound | Job time | Decision |
|---|---:|---:|---:|---:|---:|---|
| Uniform, k dt = 0.044 | 3.0906 | 3.1373 | 0.1860 | 0.2609 | 6.698 s | Fail |
| Six startup cuts, k dt = 0.05 | 0.1249 | 0.1774 | 0.0314 | 0.1017 | 7.212 s | Pass |

The uniform run failed the A@0 and B@0 mean checks. Refinement passed all
six comparisons at a 7.7% increase in measured ARM job time for this run.
Model setup took 0.076 and 0.112 s respectively. The exact CPU references
took 6.57 and 6.53 s on 16 workers. Neither board job reported a flagged
record or a UDP retry. The decision does not extend to other voxels,
earlier times, tighter tolerances or other models.

To reproduce on a board serving the banked image, run

```text
python stage3/net_vx_check.py --cases refine refine_short growlin --json stage3/results_vx_refinement.json
python study/w6_refinement.py --board --n 8192 --nref 16384 --workers 16 --seed 1901 --levels 0 --kdt .044
python study/w6_refinement.py --board --n 8192 --nref 16384 --workers 16 --seed 1901 --levels 6
```

The last two commands each emit one JSON line. In those rows `programmed=false`
means the image was already running when the ensemble started.

### Reference cost

`python study/w6_validation_cost.py` forces 8,192 CUDA trajectories with an
exact CPU check and disables fallback for measurement. All rows use the same
0.20 limit and first two moments. Times are extra reference wall times on one
host, excluding pilots, setup and production.

| Cuts | Outputs | Power target | Looks planned | Exact budget | Used | Seconds | Decision |
|---:|---|---|---:|---:|---:|---:|---|
| 0 | Corner | Default | 2 | 1,180 | 590 | 0.402 | Fail |
| 6 | Corner | Default | 2 | 1,180 | 1,180 | 0.731 | Unresolved |
| 6 | Corner | Default | 1 | 1,034 | 1,034 | 0.617 | Unresolved |
| 6 | All 192 | Default | 1 | 2,092 | 2,092 | 1.189 | Unresolved |
| 6 | Corner | 0.80 | 1 | 1,915 | 1,915 | 1.149 | Unresolved |
| 6 | Corner | 0.80 | 2 | 2,143 | 2,143 | 1.257 | Unresolved |

The interim check saved half the budget for the clear failure. For the refined
GPU run the interim check added work. Limiting the scientific question to the
corner reduced the single-look budget by 51%. It also narrowed the scope of
the result. The full-grid check included 14 constant and 34 sparse values.
These smaller GPU checks did not establish equivalence.

To separate sample cost from solver bias, `python study/w6_validation_cost.py --trials 200`
replays paired trials with three independent standard normal outputs and a shift
in the first mean. Each trial uses 8,192 production samples and the same reference
stream across policies. At zero shift, a single look passed 45/200 times with
the default detection budget and 182/200 with `check_power=0.8`. Two looks passed
32/200 and 167/200 respectively. At the 0.20 boundary every policy returned
unresolved in all trials. At a shift of 0.50 all trials failed and both staged
policies stopped at the first look. These are results for a Gaussian control.
They do not establish coverage for sparse or non-Gaussian lattice counts.
