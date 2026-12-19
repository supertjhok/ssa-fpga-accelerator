# Stage 2: one Design A lane in RTL

**Goal** ([design_space.md §7](../docs/design_space.md)): RTL for one lane, bit-exact with the
stage-1 model, synthesised out of context on the ZC706 part (xc7z045ffg900-2) for real DSP, LUT,
BRAM and clock figures.

## Files

| File | What it is |
|---|---|
| [rtl/lane_a.sv](rtl/lane_a.sv) | The lane: one event per clock, `K_SLOTS` = 64 trajectories interleaved round-robin, about 50-stage pipeline (no hazards: a slot reissues only after its write-back) |
| [rtl/ssa_common.sv](rtl/ssa_common.sv) | Delay lines, pipelined multipliers, round-to-24-bits, the segmented-polynomial unit (`−ln u` and `1/A`), xoroshiro128** state update |
| [gen_model.py](gen_model.py) | Writes `lane_model_pkg.sv` for a model: reaction structure, stoichiometry, default rate constants, coefficient ROMs, formats; and the slots' RNG states |
| [tb/tb_lane_a.sv](tb/tb_lane_a.sv) | Loads the slots, runs until all reach T, dumps each slot in the C copy's `traj` format |
| [sim.py](sim.py) | XSIM run + `stage1/c/lane_a.exe` on the same trajectories; every field of every slot must match |
| [synth_ooc.tcl](synth_ooc.tcl) | Out-of-context synthesis, placement and routing; utilisation, timing and power reports |
| [sim_tl.py](sim_tl.py) | Timeline mode (W5) through the top: every record of every slot against the C copy, pauses answered as the ARM does |
| [rtl/rat_unit.sv](rtl/rat_unit.sv), [synth_rat.tcl](synth_rat.tcl) | R3 cost study: one rational propensity unit (Hill n ≤ 4, Michaelis–Menten), out of context |
| [rtl/diffuse_unit.sv](rtl/diffuse_unit.sv), [tb/tb_diffuse.sv](tb/tb_diffuse.sv), [sim_diffuse.py](sim_diffuse.py), [synth_diffuse.tcl](synth_diffuse.tcl) | W6: the voxel-slot lane's diffusion unit ([docs/voxel_lane.md](../docs/voxel_lane.md)); XSIM bit-exact against stage1/ssa_model/diffuse.py (`python stage2/sim_diffuse.py [--S 4]`), out-of-context synthesis. Gate level at the board image's parameters: `vivado -mode batch -source ../../synth_diffuse.tcl -tclargs 5.0 funcsim 4 16 64 24 32 4` in stage2/build/diffuse_gl_S4_N16, then `python stage2/sim_diffuse.py --S 4 --ns 16 --hm 4 --netlist` (minutes; docs/voxel_lane.md §4.2) |
| [rtl/voxel_lane.sv](rtl/voxel_lane.sv), [tb/tb_voxel.sv](tb/tb_voxel.sv), [sim_voxel.py](sim_voxel.py), [synth_voxel.tcl](synth_voxel.tcl) | W6: the voxel-slot lane = lane_a (timeline mode, bulk RESUME) + the diffusion unit + barriers; XSIM bit-exact against stage1/ssa_model/voxel.py (`python stage2/sim_voxel.py [--full] [--size 16 16]`), out-of-context synthesis |
| [sim_vtop.py](sim_vtop.py) | W6: voxel-slot lanes through ssa_top's register bus (`VXMASK`; ops VX_CFG, VX_SET; host.py `load_voxel`), records through the record DMA; bit-exact against voxel.py (`python stage2/sim_vtop.py [CASE ...] [--size 16 16]`); the board runs the same program (stage3/run_vboard.py) |

Run: `python stage2/sim.py MODEL.net T`. Synthesis: generate the package into a build directory, then
`vivado -mode batch -source ../../synth_ooc.tcl -tclargs 5.0 impl` from there.

## How the lane works

- **Issue.** Each clock, one slot reads its counts and RNG state.
- **Propensities.** All M propensities are computed in parallel, specialised per reaction type at
  elaboration:
  - order 0: P = C, no multiplier;
  - order 1: P = C × x on one DSP. The 17-bit count is below 24 bits, so rounding would leave it
    unchanged and is skipped;
  - order 2: count product on one DSP, rounded to 24 bits, then × C on a second DSP.

  Then leading-one detection, a 2-way max/min tree for the shared exponent E (one compare-select
  per stage), a two-stage barrel shift to align, and a Brent-Kung prefix sum. A0 comes out of the
  up-sweep at the same cycle a Kogge-Stone tree would give it; the other sums complete in the
  down-sweep, before the selection needs them.
- **Waiting time and selection** run alongside:
  - `−ln u` is computed from the first draw, early;
  - `1/A0` and the 49×49 selection multiply run after A0;
  - the selection compares every prefix sum against the target, then a priority encoder picks the
    reaction.
- **End of the event.** Time, counts, RNG state and statistics are read again by slot near the
  end, each into a register one cycle before use. The same late ports serve the readout when the
  pipeline is empty, so no memory needs a third read port.
- **Write-back** follows the specification's three outcomes:
  - absorbed: no statistics change;
  - stop at T: truncation and gap counters only;
  - event: everything updates.

**Timing discipline.** Every stage is one short step: one adder, one compare-select, one mux level
or one multiplier stage. In the placed-and-routed lanes the worst paths (0.2–0.6 ns slack at
200 MHz) are spread over unrelated small steps (the τ shift, `t + τ`, memory write data), not
concentrated in any one chain.

## Results (2026-12-15)

**Bit-exact against the specification, all 8 models**, at 17-bit counts and 64 slots. Every field
of every slot is identical: event count, final time, stalls, truncations, negative and overflow
counts, absorbed flag, gap counter and final state. That is 3.1 × 10⁶ events in total.

| Model | T | Events | Events per clock |
|---|---:|---:|---:|
| birth–death | 2 | 1,401 | 0.62 |
| dimerisation (homodimer) | 5 | 4,411 | 0.80 |
| two-stage gene expression | 5 | 31,839 | 0.84 |
| telegraph | 20 | 1,946 | 0.67 |
| isomerisation, 10⁵ molecules | 0.05 | 427,085 | 0.97 |
| dimerisation, 4,000 molecules | 0.2 | 65,057 | 0.95 |
| multistate (9 / 18) | 2 | 562,313 | 0.97 |
| Vilar oscillator (9 / 16) | 5 | 2,018,986 | 0.94 |

Events per clock is below 1 only because slots finish at different times. In steady state the lane
does one event per clock.

**Out of context, placed and routed at 200 MHz (xc7z045ffg900-2):**

| | Multistate, first RTL (24-bit counts) | Multistate, now | Vilar, now |
|---|---:|---:|---:|
| Timing at 200 MHz | met, 207 MHz | met, WNS +0.23 ns (209 MHz) | met, WNS +0.32 ns (213 MHz) |
| LUT | 18,267 | **13,542** (−26 %) | 11,738 |
| of which LUTRAM/SRL | 3,071 | 2,176 | 1,920 |
| DSP48E1 | 65 | **46** (−29 %) | 40 |
| FF | 12,974 | 10,988 | 9,396 |
| BRAM tiles | 10.5 | 17.5 | 17.5 |
| Power, vectorless estimate | 1.41 W + 0.21 W static | 1.24 W + 0.21 W | 1.09 W + 0.21 W |

BRAM went up because three slot memories (time, RNG, statistics) now have few enough read ports for
Vivado to put them in block RAM instead of LUTs. BRAM is not scarce (545).

**What fits on the XC7Z045.** After the about 25 k LUT shell, 193 k LUTs and 720 DSPs remain:

| Model | Lanes by LUT | Lanes by DSP | Lanes | Events/s at 200 MHz |
|---|---:|---:|---:|---:|
| multistate | 14 | 15 | **14** (was 10) | 2.8 × 10⁹ |
| Vilar | 16 | 18 | **16** | 3.2 × 10⁹ |

That is 1.5–1.8× the best GPU throughput (1.8 × 10⁹ on multistate, 2.1 × 10⁹ on Vilar).

**First energy indication (not a measurement).** Vivado's vectorless estimate is 1.24 W dynamic
per multistate lane, about 6.2 nJ/event, and 1.09 W per Vilar lane, about 5.5 nJ/event. The GPU
bar is 25–40 nJ/event net and 50–70 gross. The claim stands or falls on the board's 12 V
measurement in stage 3.

## What changed in the LUT diet

| Change | Saving | Effect on timing |
|---|---|---|
| 17-bit counts (`--count-bits`, default 17; the models need ≤ 13 bits, and overflow is flagged) | count products 1 DSP instead of 2; narrower memories, adders and order-1 shifters | none |
| Order-0/1 propensities specialised: no count-product multiply, no rounding | 11 DSPs and 11 rounding units on multistate | removes the old critical path |
| Brent-Kung prefix sum (30 adders) instead of Kogge-Stone (59) | about 1.5 k LUT | same one adder per stage; A0 no later |
| Readout through the late read ports; late reads registered | one read port each on counts, time and statistics; three memories move to BRAM | shorter: the memory read no longer feeds the write-back adders in the same cycle |
| Rounding unit split into 3 stages (bit length; shift; increment) | – | the old worst path (12 logic levels) gone |
| 2-way max/min tree instead of 4-way | – | one compare-select per stage instead of three |
| `L = z1·ln2 − poly` over two stages | – | the constant multiply and the subtract no longer share a cycle (this path failed by 0.55 ns once the rest moved) |

The pipeline is now about 50 stages, so `K_SLOTS` went from 48 to 64. That is the depth of a
LUTRAM primitive, so it costs nothing.

**What is left.** The largest remaining blocks:
- the 16–18 alignment shifters, about 250 LUTs each;
- the prefix adders and the 53-bit selection compares;
- the delay lines into the selection compare, about 18 × 53 bits of SRL.

The delay lines could move to BRAM, about 900 LUTs per lane for about 14 BRAM tiles, if LUTs
become binding again.

## Configurable lane (2026-12-15)

`gen_model.py --configurable M_MAX N_MAX` (also `sim.py`) builds the same RTL with `CONFIG = 1`:
- each reaction's type and reactant species are run-time inputs (`cfg_rt`, `cfg_ra`, `cfg_rb`);
- the stoichiometry is a table loaded through `ld_dwe` / `ld_daddr` / `ld_ddata`;
- a model with fewer reactions or species is padded: zero rate constants, zero counts.

A new network then needs only new tables, not a new bitstream. Every reaction gets the order-2
datapath, plus a pipelined species selector for each operand.

**Bit-exact:** 10 models in both builds (per-model and configurable 24 × 12), 3.18 × 10⁶ events,
every field identical. The 10 include two SBML files (DSMTS 003 and 004) imported by
[compiler/](../compiler).

**Placed and routed at 200 MHz, final RTL (all four from the same source):**

| Lane | WNS | LUT | DSP | BRAM | FF | Dynamic power (vectorless) | Lanes on XC7Z045 | Events/s | nJ/event (dynamic) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| per-model, multistate (18 × 9) | +0.39 ns | 14,519 | 46 | 4.5 | 11,393 | 1.09 W | 13 | 2.6 × 10⁹ | 5.4 |
| per-model, Vilar (16 × 9) | +0.31 ns | 11,625 | 40 | 17.5 | 9,556 | 1.11 W | 16 | 3.2 × 10⁹ | 5.6 |
| configurable 24 × 12 | +0.22 ns | 25,527 | 69 | 6 | 18,161 | 1.77 W | 7 | 1.4 × 10⁹ | 8.9 |
| configurable 32 × 16 | +0.28 ns | 32,838 | 85 | 6.5 | 23,378 | 2.27 W | 5 | 1.0 × 10⁹ | 11.4 |

Lanes on the XC7Z045: LUT-bound in every case, assuming 193 k LUTs and 720 DSPs remain after the
shell. Events/s at 200 MHz. For comparison, the best GPU does 1.8 × 10⁹ events/s on multistate at
25–40 nJ/event net.

- **Cost of configurability.** The configurable lane is 1.8–2.3× the per-model lane: roughly
  0.9 k LUT and 2 DSP per reaction slot. Most of it is what every slot needs anyway (alignment
  shifter, prefix and compare, delay lines), plus the two species selectors and the second DSP
  that a fixed order-0/1 reaction would not need.
- **Vivado's memory choice varies between runs.** It sometimes puts the time, RNG and statistics
  memories in BRAM and sometimes in LUTRAM; multistate measured 13.5 k LUT one run and 14.5 k the
  next. A `ram_style` attribute would pin it, but the BRAM read paths are among the tighter ones.
- **Timing fixes made while adding this,** each splitting one slow step:
  - the stoichiometry-table read is registered twice;
  - the write-back's done flag is read a cycle early;
  - the waiting time is computed in three steps: shift amounts, then the shift, then the rounding
    increment.

  The pipeline is 52 stages, below K = 64.

**Reading.**
- Even the 32 × 16 configurable lane array (5 lanes) beats the GPU on energy per event by about
  2–3×. A 24 × 12 array (7 lanes) almost matches the GPU's throughput.
- Per-model builds keep about 2× in both throughput and energy, so they stay worth offering as a
  "fast mode".
- A middle course: a few configurable sizes (for example 16 × 8, 24 × 12, 32 × 16) as prebuilt
  bitstreams, with the planner picking the smallest that fits.

## Size set (2026-12-15)

Decision: a few prebuilt configurable sizes, plus per-model builds as a fast mode.
`gen_model.py` / `sim.py --configurable auto` pick the smallest size in `gen_model.SIZES` that holds
the model; a model larger than all of them needs a per-model build (or, later, a Design B lane).

| Size (reactions × species) | WNS at 200 MHz | LUT | DSP | BRAM | Dynamic power | Lanes (LUT-bound) | Events/s | nJ/event |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 × 16 | +0.42 ns | 18.0 k | 53 | 19.5 | 1.51 W | 10 | 2.0 × 10⁹ | 7.6 |
| 24 × 16 | +0.28 ns | 24.8 k | 69 | 19.5 | 1.98 W | 7 | 1.4 × 10⁹ | 9.9 |
| 32 × 16 | +0.28 ns | 32.8 k | 85 | 6.5 | 2.27 W | 5 | 1.0 × 10⁹ | 11.4 |

- **Species are nearly free** (24 × 12 was 25.5 k LUT, 24 × 16 24.8 k: inside Vivado's run-to-run
  spread), so every size takes 16 species; reactions set the cost, about 0.9 k LUT each.
- Vilar (16 reactions) fits 16 × 16; multistate (18) takes 24 × 16. Bit-exact at the auto-picked
  sizes: dimerisation, DSMTS 003 (SBML), Vilar, multistate.
- Each size is one bitstream per board, built once; a new model needs only its tables.

## Multi-lane top (2026-12-15)

[rtl/ssa_top.sv](rtl/ssa_top.sv) holds `L` configurable lanes behind one 32-bit register bus (map
in [rtl/ssa_regs.sv](rtl/ssa_regs.sv), mirrored in [host.py](host.py)). Each lane can run a
different model of the build's size.

- **Commands.** `SEL` is a lane mask, and commands go to every selected lane: set a reaction, load
  a stoichiometry row, set the time format, or load a slot (counts plus RNG state). One model can
  be broadcast to several lanes; slot loads go to one lane each, so the RNG streams differ.
- **Narrow broadcast.** Only the 32-bit write data and 12-bit address are broadcast, through `BP`
  register stages ([rtl/lane_slice.sv](rtl/lane_slice.sv)). Each slice keeps its own staging copy,
  its model registers and a command decoder, so the wide vectors (272-bit counts, 128-bit RNG
  state) never cross the die.
- **Readout word by word.** Each slice picks the 32-bit word locally, so only an L:1 32-bit mux
  crosses lanes. A read returns 5 + BP cycles after it is issued. Reads see every earlier write,
  including status a lane returns for it (the ERR flag of a refused command).
- **Safety.** Loads, model writes and readout need the lane idle (`RUN` bit low for K cycles,
  shown in `IDLE`). A command reaching a busy lane is skipped and sets `ERR`.
- **Host program.** [host.py](host.py) writes the bus program that loads models, loads slots, runs
  and reads out. That program is also the model image the ARM driver will write over AXI in
  stage 3. [tb/tb_top.sv](tb/tb_top.sv) replays it.

**Bit-exact** ([sim_top.py](sim_top.py), every slot of every lane against the C copy):

| Build | Lanes | Events | Result |
|---|---|---:|---|
| 16 × 16 | dimerisation, DSMTS 003 (SBML), dimerisation (same broadcast load, other streams), telegraph | 12,371 | PASS |
| 24 × 16 | multistate, Vilar, DSMTS 004 (SBML) | 1,056,849 | PASS |

The first run also sent a command to running lanes: it set ERR, the write cleared it, and the
results were unchanged.

**Full chip** ([synth_top.tcl](synth_top.tcl), whole array placed and routed out of context on
the XC7Z045, 200 MHz): 10 lanes of 16 × 16, `BP = 2`.

| WNS | LUT | Slices | FF | DSP | BRAM | Dynamic power (vectorless) | Peak events/s | nJ/event |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| +0.23 ns (209.8 MHz) | 185.2 k (85 %) | 52.6 k (96 %) | 140 k (32 %) | 530 (59 %) | 195 (36 %) | 11.4 W | 2.0 × 10⁹ | 5.7 |

The worst paths are inside the lanes, the same ones as in the single-lane builds. Getting there took
two fixes, both on the broadcast:
- **First run: −17 ps.** Every worst path started at the last broadcast address register, which fed
  the decoders of all ten slices. Fix: a per-slice input register, so all decoding is local.
- **Second run: +2 ps.** Synthesis had merged the ten new registers with an identical one in the
  top, recreating the high-fanout net. `dont_touch` keeps one per slice (final row above).

The 18.5 k LUT per slice is the standalone lane plus about 0.5 k for the slice's registers.
Slices are 96 % used, so the device is effectively full. The array still needs the stage 3 shell
(AXI and DMA): if that shell does not fit, the array drops to 9 lanes.

## Record DMA (2026-12-15)

Finished trajectories (refill mode) leave the lanes through a DMA instead of register reads:
- each slice shows one 64-bit beat of its head record, picked by a broadcast beat index;
- a record mux in [rtl/ssa_top.sv](rtl/ssa_top.sv) takes whole records from the lanes round-robin
  (a 6-cycle cooldown per lane after a pop), tags the lane into word 0 (bits 15:12), and only
  starts a record when the DMA FIFO has room for two;
- [rtl/rec_dma.sv](rtl/rec_dma.sv) is an AXI4 write master: a 512-beat block-RAM FIFO, bursts of
  at most 16 beats that never cross 128 bytes, up to 8 in flight, a ring of 2^LOG2 bytes with
  free-running beat pointers (`DMA_WR` advances on write responses, the consumer writes `DMA_RD`),
  and a flush of partial bursts after 32 quiet cycles. Registers `DMA_CTL/BASE/LOG2/RD/WR/ST/NREC`
  in [rtl/ssa_regs.sv](rtl/ssa_regs.sv); `ID` is now 0x55A0_0003.

[tb/tb_top.sv](tb/tb_top.sv) has an AXI slave memory model with random ready and response delays
that checks the protocol (burst boundaries, W after AW, WLAST), and op D consumes the ring as the
ARM does. `sim_top.py --dma LOG2` runs it.

| Run (simulation, every record against the C copy) | Lanes | Events | Result |
|---|---:|---:|---|
| 16 × 16, refill 1,500, 1 KB ring (wraps and fills many times) | 1 | 12,433 | PASS |
| 16 × 16, refill 200, 4 KB ring | 3 | 28,039 | PASS |
| 16 × 16, refill 300, 64 KB ring, 10 mixed models | 10 | 126,362 | PASS |
| 24 × 16, refill 100, multistate + decay | 2 | 941,965 | PASS |
| 32 × 16, refill 100, chain15 (32 × 15) + multistate | 2 | 1,137,688 | PASS |

The register-bus drain and batch mode were rerun with the DMA in the RTL (DMA disabled) and still pass.

**xsim trap:** with `$fatal` calls in the testbench's AXI model process, xsim 2026.1 crashed while
initialising the simulation (`XSIM 43-3915`, empty crash log). The testbench now prints `FATAL:`
and calls `$finish`. Variables declared inside the case item for op D also made the loop misbehave
(it never saw the ring advance); they are now declared at the top of the process.

## Timeline mode (W5, 2026-12-18)

Growth, division, time events, parameter steps and an output grid run on the lanes; the design is
[../docs/board_tier1.md](../docs/board_tier1.md). What a slot does: besides its event clock, it keeps
a grid clock (next grid time g, index k), a window (index w, its end nb) and a paused bit. A step
that would cross the earliest of nb, g and T instead stops there (ties: window, then grid, then T),
discards the attempt's two random draws (as the specification does) and:
- at a grid time, writes a GRID record (counts, t, statistics so far) and steps g;
- at a window end, moves to the next window (or wraps), whose constants the reactions read from a
  per-reaction block RAM of 512 windows; a window marked `pause` first writes a PAUSE record and
  stops the slot until the ARM sends RESUME (with new counts: the division or event it ran);
- at T, writes the FINAL record and refills or finishes, as before.

Window constants come from the compiler ([../ssafpga/lane_w5.py](../ssafpga/lane_w5.py)): volume
windows of at most ε = 1 % volume change with the window-average factor per reaction order, time
events and parameter steps as window boundaries, the grid's times snapped to them.

Registers: STG_W, STG_DL/DH, STG_WF, STG_GL/GH, STG_DGL/DGH, STG_GN, STG_WRAP (0x033–0x03C); ops
RESUME 8 (allowed while running), SET_WIN 9, SET_GRID 10; SET_MODE bit 1; RSP 0x03F; record word 0
gains the kind (10:9) and k (31:16); `ID` is now 0x55A0_0004. host.py: `load_timeline`,
`decode_tl_record`, `tl_drain` (tb op E), `arm_tl_drain` (the job server's op 10).

| Check (XSIM, against the C copy) | Result |
|---|---|
| sim_tl.py, 16 × 16, 4 lanes (grid; 6 windows of a stepped birth rate; growth with division every 4 windows, wrap; two doses), refill 32, DMA | PASS: 6,960 records bit-exact (864 + 1,440 + 1,536 + 960 grid, 576 pauses), 92,598 events |
| sim.py dimerisation, per-model lane (old mode) | PASS 64/64 |
| sim.py Vilar, configurable 16 × 16 (old mode, constants from the window table) | PASS 64/64, 2.0 M events |
| sim_top.py Vilar + dimerisation, refill 40, DMA (old mode) | PASS |

Cost (out of context, 16 × 16 configurable lane, 200 MHz): 19.6 k LUT (+1.6 k, +9 %), 25.5 BRAM
tiles (+6: the window tables), 53 DSP (unchanged), WNS +0.36 ns (was +0.42).

**R3 cost study** (docs/board_tier1.md §6): [rtl/rat_unit.sv](rtl/rat_unit.sv) computes
c·xⁿ/(Kⁿ + xⁿ), n = 1..4 (n = 1: Michaelis–Menten), one result per clock in the lane's formats
(24-bit significands, the segmented-polynomial reciprocal), 34 cycles. XSIM against double
precision over 400 cases: max relative error 2.0 × 10⁻⁷. Out of context: 951 LUT, 970 FF, 14 DSP,
2 BRAM tiles, 272 MHz. It is not yet in the lane: it has no stage-1 specification or C copy.

## Next

Stage 3 is done: the array runs on the board with slot refill, the record DMA, ARM control and
power measured, in three sizes ([../stage3/README.md](../stage3/README.md)): up to 1.99 × 10⁹
events/s and 4.6 nJ/event on the PL rails, bit-exact. Note for any rebuild:
[check_ram_we.tcl](check_ram_we.tcl) runs after synthesis (see the block-RAM trap in the stage 3
README).
