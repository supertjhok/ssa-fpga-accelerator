# Stage 3: the lane array on the ZC706

The configurable lanes ([../stage2/rtl](../stage2/rtl)) run on the board behind an AXI4-Lite
register port, with a record DMA that writes finished trajectories into PS DDR. There are three
images, one per lane size: 10 lanes of 16×16, 7 of 24×16, 5 of 32×16. ARM core 0 runs every step
from model load to readout; the PC only loads a program, waits, and checks the results. Every
result below was checked against the C copy ([../stage1/c/lane_a.c](../stage1/c/lane_a.c)): field
by field, or, in hash mode, by a per-lane hash of every record plus per-slot record counts.

## Results with the record DMA (2026-12-15)

Power runs, one per image, records drained by DMA in hash mode, PL rails from the UCD90120A
sampled every 20 ms (8 s idle baseline: image loaded, clock running, lanes stopped):

| Image | Workload | Events | Board time | Events/s | Idle | Run | nJ/event gross | net of idle |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 16×16 × 10 | Vilar T=50 × 10, refill 12,000 | 17,447,628,700 | 8.761 s | **1.99 × 10⁹** | 3.87 W | 9.17 W | **4.61** | 2.66 |
| 24×16 × 7 | multistate T=0.5 × 7, refill 100,000 | 4,781,294,333 | 3.417 s | **1.40 × 10⁹** | 3.50 W | 8.39 W | 6.00 | 3.49 |
| 32×16 × 5 | chain15 T=20 × 5, refill 300,000 | 9,037,551,216 | 9.041 s | **1.00 × 10⁹** | 3.04 W | 6.37 W | 6.38 | 3.34 |

Every lane ran at 1.00 event per cycle, the design's peak; 120,640, 700,448 and 1,500,320 records.
The Vilar run reproduces the bus-drain run below exactly (same events, same time): for long
trajectories the drain never mattered. chain15 ([../stage1/tests/models/chain15.net](../stage1/tests/models/chain15.net),
32 reactions × 15 species) is a synthetic chain written to fill the 32×16 lane; no model in the
repository needs it otherwise. multistate (18 × 9) is the one model that needs 24×16.

**Record drain, short trajectories.** 10 lanes of dimerisation T=5 (about 69 events per
trajectory), refill 20,000 each: 200,640 records, 13,782,539 events, all bit-exact.

| Drain | ARM build | Board time | Events/s | Records/s |
|---|---|---:|---:|---:|
| Register bus (op Q, 20 reads per record) | -O0 | 0.747 s | 1.8 × 10⁷ | 0.27 M |
| Register bus | -O2 | 0.547 s | 2.5 × 10⁷ | 0.37 M |
| DMA, copy | -O0 | 0.373 s | 3.7 × 10⁷ | 0.54 M |
| DMA, copy | -O2 | 0.121 s | 1.1 × 10⁸ | 1.66 M |
| DMA, copy, prefetch 256 B ahead | -O2 | 0.071 s | **1.9 × 10⁸** | **2.81 M** |
| DMA, hash, prefetch | -O2 | 0.079 s | 1.7 × 10⁸ | 2.52 M |

The DMA path is 7.7× the register bus. It is still bound by the ARM, at about 200 MB/s of ring
reads: every ring line is a cold miss (the ring is outer non-cacheable, so the L2 never holds it),
and a 1 KB prefetch distance gains nothing over 256 B. At the lanes' peak (10 events per cycle)
the 13.8 M events would take 6.9 ms; the board took 71 ms. Further gain would need a second consumer (core 1) or a ring the
L2 can prefetch (outer cacheable, with L2 invalidation per range).

Functional runs with the DMA in copy mode (every record, field by field):

| Image | Run | Events | Records | Events/s |
|---|---|---:|---:|---:|
| 16×16 × 10 | refill 2,000, 10 mixed models (Vilar, dimerisation, DSMTS 003/004, telegraph, decay) | 300,409,409 | 20,640 | 2.0 × 10⁸ (Vilar lane sets the time) |
| 24×16 × 7 | refill 500, multistate × 4, dimerisation, telegraph, decay | 14,175,973 | 3,948 | 7.2 × 10⁸ |
| 24×16 × 7 | same, refill 2,000, hash mode | 51,880,431 | 14,448 | 7.2 × 10⁸ |
| 32×16 × 5 | refill 500, chain15 × 2, multistate × 2, decay | 7,709,754 | 2,820 | 3.9 × 10⁸ |

JSON: [results_power_dma_vilar10.json](results_power_dma_vilar10.json),
[results_power_dma_multistate7.json](results_power_dma_multistate7.json),
[results_power_dma_chain15x5.json](results_power_dma_chain15x5.json).

## Results before the DMA (2026-12-15, first image: 10 × 16×16, register-bus drain only)

| Run | Lanes | Events | Board time | Events/s | Check |
|---|---:|---:|---:|---:|---|
| Batch, 10 mixed models (Vilar, dimerisation, DSMTS-003/004, telegraph, decay) | 10 | 32,072,382 | 57.6 ms | 5.6 × 10⁸ (lanes finish at different times) | every slot, every field |
| Refill 2,000 per lane, 10 mixed models | 10 | 86,282,503 | 0.333 s | 2.6 × 10⁸ (the longest lane sets the time) | 20,640 records |
| Refill 12,000 per lane, Vilar T=50 × 10 (power run) | 10 | 17,447,628,700 | 8.761 s | **1.99 × 10⁹** (0.996 events/cycle/lane) | 120,640 records |

Power during the 17.4 G-event run, from the board's UCD90120A (PL rails only: VCCINT, VCCAUX,
VCC1V5_PL, VADJ, VCC3V3), sampled every 20 ms:

| Window | Samples | Rails total | VCCINT |
|---|---:|---:|---:|
| Idle: image loaded, 200 MHz clock running, lanes stopped | 400 | 3.94 W | 3.36 W |
| Run | 438 | 9.15 W | 8.54 W |

**Energy per event (PL rails): 4.59 nJ gross, 2.61 nJ net of idle.** The stage-0 bar for the same
model (Vilar) is the GPU at 51 nJ gross and 25.5 nJ net ([../stage0/results/baselines.md](../stage0/results/baselines.md)).
What is not yet in the board figure:
- the PS rails (ARM cores, PS DDR). The UCD does not monitor them; a whole-board figure needs a
  meter on the 12 V input;
- the 12 V regulators' losses.
The GPU figure is whole-package and the CPU figures are RAPL package energy, so the comparison is not yet like for like.

Vivado's vectorless estimate for this image was 12.3 W dynamic; the measured run is 9.15 W on the PL rails in all, static power included.

JSON: [results_batch10.json](results_batch10.json), [results_refill10.json](results_refill10.json),
[results_power_vilar10.json](results_power_vilar10.json).

## Images

[synth/build_image.tcl](synth/build_image.tcl): a block design with the PS7 (ZC706 preset, ARM at
800 MHz):
- M_AXI_GP0 → AXI interconnect → [rtl/ssa_axil.sv](rtl/ssa_axil.sv) (AXI4-Lite slave, one
  transaction at a time) → `ssa_top` bus. Registers at 0x4000_0000 (map:
  [../stage2/rtl/ssa_regs.sv](../stage2/rtl/ssa_regs.sv));
- the record DMA ([../stage2/rtl/rec_dma.sv](../stage2/rtl/rec_dma.sv), an AXI4 write master,
  64-bit) → AXI interconnect (AXI4 to AXI3) → S_AXI_HP0 → PS DDR.

One clock: FCLK0 at 200 MHz. No 10 GbE and no PL DDR: the PS DDR holds the program, the record
ring and the results.

| Image | WNS | LUT | Slices | DSP | BRAM | Vectorless power |
|---|---:|---:|---:|---:|---:|---:|
| `img_10x16x16` | +0.030 ns | 194.9 k (89 %) | 53.7 k (98 %) | 530 | 216 | 13.0 W |
| `img_7x24x16` | +0.168 ns | 183.1 k (84 %) | 51.7 k (95 %) | 483 | 151.5 | 11.4 W |
| `img_5x32x16` | +0.128 ns | 165.8 k (76 %) | 46.9 k (86 %) | 425 | 108.5 | 10.0 W |

The first DMA builds of the two larger images failed timing by 78 and 131 ps, on the DMA's own
burst-issue decision (15 logic levels from the pending count back to itself). `rec_dma` now
registers the available beats, ring room, beats to the boundary and next address one cycle ahead;
the worst paths are back inside the lanes (16×16: the slices' DMA beat select).

Build, from a directory holding the size's `lane_model_pkg.sv` (M = 16, 24 or 32; L = 10, 7 or 5):

    python stage2/gen_model.py stage0/models/vilar_oscillator.net 50 stage3/build/img_LxMx16 --configurable M 16
    cd stage3/build/img_LxMx16 && vivado -mode batch -source ../../synth/build_image.tcl -tclargs L 2

Three builds ran side by side in separate directories without trouble.

It writes `ssa_zc706.bit` only if timing is met, and `ssa_zc706_ps7_init.tcl` for the ARM.

## ARM programs

- [arm/ssarun.c](arm/ssarun.c), core 0: interprets the bus program of
  [../stage2/host.py](../stage2/host.py) (write, read, poll, wait, mark, drain) from PS DDR, the
  same program the simulation testbench replays. Marks are global-timer stamps. Two DMA drains:
  - op 7 (D, copy): consumes the ring (16 MB at 0x1000_0000, mapped inner write-back, outer
    non-cacheable; L1-invalidated by address before each read, prefetched 256 B ahead) and
    passes every record to the output;
  - op 8 (H, hash): the same, but keeps only a per-lane sum of record hashes and per-slot record
    counts (the refill order depends on timing, so the sum is order-independent). The PC
    recomputes the sum from the C copy's records ([../stage2/host.py](../stage2/host.py)
    `rec_hash`, `encode_record`).
- [arm/pwrmon1.c](arm/pwrmon1.c), core 1 (AMP BSP): logs the UCD rails (adapted from FDFD_PE's
  `pwrmon.c`). Its control block and ring are mapped non-cacheable, so no cache maintenance
  crosses cores.
- Build: `vivado -mode batch -source arm/mk_xsa.tcl` in `C:/temp/ssa_arm` (PS-only platform; or
  copy FDFD's `zc706_ps.xsa`), then `vitis -s stage3/arm/mk_ssarun.py`. Both apps build at -O2
  (the Vitis template's default is -O0, which cost the DMA drain 3×).

## Running

    python stage3/run_board.py --size M 16 --lanes L --image stage3/build/img_LxMx16 [--program] [--pl-reset]
        [--refill N [--dma LOG2 [--hash]]] [--power IDLE_S] MODEL:T[:SEED[:FIRST]] ...

The runner encodes `sim_top.build_program` (the program the simulation runs), loads it with xsdb,
waits, reads the output back and runs `sim_top.check`, so board and simulation are checked by
the same code. `--dma 24` drains records through a 16 MB ring, `--hash` keeps only hashes (for
runs too big to read back). `--power 8` adds an 8 s idle baseline and logs power on core 1.
`--program` resets the whole Zynq before loading the bitstream (see the HP0 trap below).

## 10G images: jobs over Ethernet (2026-12-16)

The images above are driven over JTAG: every call runs xsdb (ps7_init, ELF and program download,
status polling, readback), about 48 s plus 0.1 ms per record, while the lanes themselves run for
seconds. The 10G images add the board's SFP+ link, which FDFD_PE already uses, so JTAG is needed
only to load the image and start the ARM program once per board session.

- [rtl/ssa_net.sv](rtl/ssa_net.sv): SFP+ cage P2 → 10GBASE-R PHY → MAC → IP/UDP/ARP, from
  verilog-ethernet (commit 77320a9). The PHY wrapper, gearbox shim, Si5324 start-up and GTX wizard
  script are FDFD_PE's (`boards/zc706`), read from `$SSA_FDFD_ZC706` at build time and not copied
  here. Board address 169.254.241.2, UDP port 1234, as FDFD_PE.
- [rtl/ssa_net_mbox.sv](rtl/ssa_net_mbox.sv): a 256 KiB true dual-port mailbox. The PC reads
  and writes it over UDP: write, read (≤ 8 KiB per datagram) and info requests, each one
  idempotent, so a lost reply is simply repeated. The ARM reaches it at 0x4004_0000 over
  M_AXI_GP0 (the AXI4-Lite window is 512 KiB; the lane registers stay at 0x4000_0000). The PL
  gives its contents no meaning. Simulated in xsim: [tb/tb_net_mbox.sv](tb/tb_net_mbox.sv).
- [rtl/ssa_zc706_net_top.sv](rtl/ssa_zc706_net_top.sv): `ssa_zc706_top` plus the network
  block. The image ID, readable over UDP, is 0x55A1_LLMM.
- [arm/ssajob.c](arm/ssajob.c): the job server on core 0. It polls the mailbox for a new
  sequence number, copies the bus program to PS DDR, and runs it with `ssarun`'s interpreter. The
  new drain op 9 (`S`) folds each record into per-batch moments of the species counts (Pébay's
  online update, double precision, batch = record index mod 32) and counts records per slot. It
  then writes the output words, the moments and the timings back, with the sequence number last.
- [../ssafpga/net.py](../ssafpga/net.py): the PC side (UDP transport with retries, `run_job`,
  `bring_up`). The supervisor's board engine uses it whenever a 10G image exists for the lane size.
- [net_check.py](net_check.py): the check. The set of records a lane produces is deterministic
  (only the refill order depends on timing), so the board's merged moments must equal moments of
  the C copy's records for the per-slot counts the board reports, to rounding.

**Images** (the 10G block costs about 5.6 k LUT and 79 block RAMs: no lane is lost):

| Image | WNS | LUT | Slices | BRAM | Vectorless power |
|---|---:|---:|---:|---:|---:|
| `img_10x16x16_net` | +0.082 ns | 200.3 k (92 %) | 54.4 k (99.6 %) | 295 | 14.3 W |
| `img_9x16x16_net` (spare) | +0.086 ns | 181.0 k (83 %) | 52.2 k (95 %) | 273.5 | 12.9 W |
| `img_5x32x16_net` | +0.082 ns | 171.3 k (78 %) | 50.1 k (92 %) | 187.5 | 11.0 W |
| `img_7x24x16_net` | +0.039 ns | 188.5 k (86 %) | 52.3 k (96 %) | 230.5 | 12.5 W |

**On the board (2026-12-16).** Every job's merged moments matched the C copy's records to
3 × 10⁻¹¹ relative or better. No UDP request needed a retry.

| Image, job | Records | Events | Lanes' drain | PC, whole call |
|---|---:|---:|---:|---:|
| 10×16×16, Vilar T=50 × 10, refill 2,000 | 20,640 | 2.99 × 10⁹ | 1.527 s (1.96 × 10⁹ events/s) | 1.534 s |
| 5×32×16, Vilar T=50 × 5, refill 2,000 | 10,320 | 1.49 × 10⁹ | 1.525 s (0.98 × 10⁹ events/s) | 1.550 s |
| 5×32×16, dimerisation T=5 × 5, refill 20,000 (2 species) | 100,320 | 6.9 × 10⁶ | 0.044 s (2.3 M records/s) | 0.067 s |
| 5×32×16, Vilar T=0.2 × 5, refill 20,000 (9 species) | 100,320 | 9.8 × 10⁶ | 0.105 s (0.96 M records/s) | 0.128 s |
| 5×32×16, dimerisation, refill 1 (bare call) | 325 | 2.2 × 10⁴ | < 1 ms | 22–24 ms |
| 7×24×16, multistate T=0.5 × 4, dimerisation, telegraph, decay, refill 500 | 3,948 | 1.5 × 10⁷ | 0.020 s | 0.028 s |
| 7×24×16, multistate T=0.5 × 7, refill 100,000 | 700,448 | 4.78 × 10⁹ | 3.417 s (1.40 × 10⁹ events/s, as over JTAG) | 3.437 s |

- **Per call:** 22–24 ms on the PC beyond the lanes' own time, against about 48 s over JTAG. Through
  the supervisor's board engine, which also builds the bus program, it is about 50 ms.
- **A job's lane time** is about (n + 64 L) / rate: every slot starts one trajectory and the last of
  them finish with few slots busy (Vilar, 10×16×16: 0.047 s + n / 13,950 per s).
- **Bring-up:** about 100 s, once per board session (system reset, image load, job-server start over
  JTAG). After that the board answered over UDP at once.
- **The moment drain on the ARM:** about 0.27 µs per record plus 0.086 µs per species. It matters
  only for trajectories of under about 100 events; long trajectories are lane-bound, as before.
- **Through the supervisor:** 100,000 Vilar trajectories on the board in 7.6 s, against 7.3 s
  predicted. Over JTAG the same job took 115 s. With the CPU and GPU as well: 4.2 s, against 4.0 s
  predicted ([docs/supervisor_scope.md](../docs/supervisor_scope.md) §8.5).

Build (each in its own directory; see the command reference for `SSA_VETH` and `SSA_FDFD_ZC706`):

    vivado -mode batch -source ../../synth/build_image.tcl -tclargs L 2 1 M
    sh stage3/synth/run_net_builds.sh img_9x16x16_net:9:16 img_7x24x16_net:7:24 img_5x32x16_net:5:32

Run:

    python stage3/net_check.py --image stage3/build/img_9x16x16_net --size 16 16 --lanes 9 \
        --refill 2000 stage0/models/vilar_oscillator.net:50 ...

## Timeline mode on the board (W5, 2026-12-18)

The lanes now run output grids, growth (volume windows), division and time events
([../docs/board_tier1.md](../docs/board_tier1.md), [../stage2/README.md](../stage2/README.md)). The
ARM job server ([arm/ssajob.c](arm/ssajob.c), version 2) gains op 10, the timeline drain: GRID and
FINAL records go into moments per grid time and species (a trajectory's records share a jackknife
batch); each PAUSE record gets the window's actions (binomial halving by popcounts, event
assignments; [../include/ssa_w5.h](../include/ssa_w5.h), the same code as the C copy's) on its
counts, with the slot's own division stream, and then RESUME with the new counts. Moments larger than
the mailbox's 20 KB moment area go to its program area (192 KB), free once the program is in DDR.
The supervisor's board engine runs timeline problems over 10G only.

**Images** (rebuilt with the W5 lanes; the pre-W5 bitstreams are kept in each `pre_w5/`):

| Image | Lanes | WNS | LUT | Slices | BRAM | DSP | Vectorless power |
|---|---:|---:|---:|---:|---:|---:|---:|
| `img_9x16x16_net` | 9 (was 10) | +0.086 ns | 193.2 k (88 %) | 54.3 k (99.4 %) | 377 | 477 | 13.8 W |
| `img_7x24x16_net` | 7 | +0.079 ns | 201.7 k (92 %) | 54.5 k (99.8 %) | 339 | 483 | 14.4 W |
| `img_5x32x16_net` | 5 | +0.038 ns | 180.2 k (82 %) | 52.0 k (95 %) | 285 | 425 | 12.9 W |

The 10 × 16×16 build failed in placement (236 k LUT before optimisation, 108 %). The JTAG-only
images (`img_10x16x16` etc.) are pre-W5 (ID 0x55A0_0003) and do not match the new register map.

**Checks on the board** ([net_tl_check.py](net_tl_check.py), all three images, the four timeline
cases of stage1/tests/test_tl_bitexact.py): **4/4 on each image**.
- Copy jobs, 2 lanes, one trajectory per slot: every record (grid, pause, final) equals the C copy's,
  with 512 division pauses and 256 dose pauses answered by the ARM.
- Moment jobs, every lane, refill 200: moments per grid time equal the C copy's to 2 × 10⁻¹³ relative,
  with equal event counts (9 × 16×16: 2,376 trajectories, 9,504 division pauses, 1.25 M events).
- The ARM drains 1.6–2.2 M timeline records/s (pauses included).
- Old mode on the new 5 × 32×16 image (net_check.py, Vilar T=10 × 5, refill 2,000): exact,
  9.8 × 10⁸ events/s, as before.
- Through the supervisor (study/w3_check.py `--engines board --ref rssa_cpu`, 20,000 trajectories
  per case): 6/6 statistically equal to hybrid.c's exact mode (max|Z| ≤ 2.31), e.g. Vilar with growth,
  division and kept genes in 1.3 s.

## Saved 10G images

The supervisor looks for complete bundles in a sibling directory named
`SSA_ZC706_images` for a checkout named `SSA_ZC706`. Set `SSA_IMAGE_STORE`
to use another location. On this machine the store is
`C:\dev\SSA_ZC706_images`, outside both Git and the Vivado build tree.
Run `python -m ssafpga.images` to verify the saved bundles.
Each contains the bitstream, PS7 startup Tcl, image ID, matching job server
and version, and a SHA-256 manifest. Copy the store separately when moving
to a new computer. A Git clone contains the source and build instructions.

| Workload | IDs | Server |
|---|---|---|
| Direct lanes, including timeline observables | 55A10910, 55A10718, 55A10520 | v5 |
| Affine source or count threshold | 55A30810, 55A30618, 55A30520 | v5 |
| Original voxel ensemble | 55A10410 | v4 |
| Refined voxel ensemble | 55A20410 | v4 |
| W7 live-slot scan | 55B20100 | v6 |
| [W7 scan and tree repair](../docs/w7_design_b.md) | 55B30101 | v7 |
| [W7 four-lane array](../docs/w7_design_b.md#four-lane-integration) | 55B40401 | v8 |
| [W7 five lanes, private tables](../docs/w7_design_b.md#five-lane-integration) | 55B50501 | v9 |
| [W7 five lanes, paired tables](../docs/w7_design_b.md#five-lane-integration) | 55B50502 | v9 |
| [W7 five lanes, autonomous service](../docs/w7_design_b.md#autonomous-five-lane-service) | 55B60501 | v10 |
| [W7 PS DDR and resident subtree](../docs/w7_design_b.md#ddr-backed-selection) | 55B70101 | v11 |
| [W7 PS DDR and FPGA proposals](../docs/w7_design_b.md#ddr-proposal-engine) | 55B80101 | v12 |
| [W7 autonomous DDR repair](../docs/w7_ddr_auto.md) | 55B90101 | v13 |
| [W7 direct DDR reads via HP0](../docs/w7_ddr_hp.md) | 55BA0101 | v14 |
| [W7 PL DDR3 with temperature monitoring](../docs/w7_ddr_mig.md) | 55BB0101 | v15 |
| [W7 pipelined PL DDR3, five resident blocks](../docs/w7_ddr_pipe.md) | 55BC0101 | v16 |
| [W7 overlapping proposal rounds](../docs/w7_ddr_flow.md) | 55BD0101 | v17 |
| [W7 concurrent cold search and extended DDR](../docs/w7_ddr_wide.md) | 55BE0101 | v18 |
| [W7 concurrent repair reads](../docs/w7_ddr_prefetch.md) | 55BF0101 | v19 |
| [W7 paired cold lookup](../docs/w7_ddr_pair.md) | 55C00101 | v20 |
| [W7 four-way cold lookup](../docs/w7_ddr_quad.md) | 55C10101 | v21 |

W7 uses the same 10G mailbox and separate handlers. For v10 use
`stage3/arm/build_ssab.ps1 -Five auto` and
`python stage3/run_w7_array.py --five auto --load --archive`.
For v11 use `stage3/arm/build_ssab.ps1 -Paged` and
`python stage3/run_w7_ddr.py --check-capacity --load --archive`.
For v12 use `stage3/arm/build_ssab.ps1 -Proposals` and
`python stage3/run_w7_ddr.py --proposals --slots 16 --check-capacity --load --archive`.
For v13 use `stage3/arm/build_ssab.ps1 -Autonomous` and
`python stage3/run_w7_ddr.py --auto --slots 16 --check-capacity --load --archive`.
For v14 use `stage3/arm/build_ssab.ps1 -Direct` and
`python stage3/run_w7_ddr.py --hp --slots 16 --check-capacity --load --archive`.
For v15 use `stage3/arm/build_ssab.ps1 -Mig` and
`python stage3/run_w7_ddr.py --mig --slots 16 --check-capacity --load --archive`.
For v16 use `stage3/arm/build_ssab.ps1 -Pipe` and
`python stage3/run_w7_ddr.py --pipe --slots 16 --check-capacity --load --archive`.
For v17 use `stage3/arm/build_ssab.ps1 -Flow` and
`python stage3/run_w7_ddr.py --flow --slots 16 --check-capacity --load --archive`.
For v18 use `stage3/arm/build_ssab.ps1 -Wide` and
`python stage3/run_w7_ddr.py --wide --slots 16 --check-capacity --load --archive`.
For v19 use `stage3/arm/build_ssab.ps1 -Prefetch` and
`python stage3/run_w7_ddr.py --prefetch --slots 16 --check-capacity --load --archive`.
For v20 use `stage3/arm/build_ssab.ps1 -Pair` and
`python stage3/run_w7_ddr.py --pair --slots 16 --check-capacity --load --archive`.
For v21 use `stage3/arm/build_ssab.ps1 -Quad` and
`python stage3/run_w7_ddr.py --quad --slots 16 --check-capacity --load --archive`.
The supervisor checks each saved bundle's hashes, image ID, geometry
and server version. The five-lane image runs groups of 64 streams.
The DDR images take groups of 16 for a larger coupled model. The supervisor
prefers a verified v21 bundle, with v20, v19 and v18 supporting the same capacity.
Models up to 40,960 reactions can use v17
or v16. For models up to 32,768 reactions v15, v14 and v13 also qualify.
All nine support autonomous repair,
cached models and adaptive residency.
Version 12 uses FPGA proposals with
ARM repairs. Version 11 pins one block and uses ARM proposals.
Run `ssafpga images` to verify saved releases offline.

The v9 builds use
`stage3/arm/build_ssab.ps1 -Five shared` and
`stage3/run_w7_array.py --five shared --load --archive`. Use `private`
in both commands for the comparison image. For v8, use
`stage3/arm/build_ssab.ps1 -Array` and `stage3/run_w7_array.py --load --archive`.
The v8 server supports one to four active lanes. For v7, build
`ssajob.elf` with `stage3/arm/build_ssab.ps1` alongside the W7 bitstream.
After loading and testing the new build, `stage3/run_w7.py --load --archive`
saves its complete bundle. A resident server is reused without overwriting
an archive. The supervisor uses `board_b` for compatible static networks
outside the direct-lane geometry. All W7 transfers and polling use UDP.

The runtime checks the model features, geometry and live image ID. If a
compatible image is already serving it can reuse the board. Otherwise it
loads the selected bundle over JTAG and confirms the live ID before use.
The release list excludes failed builds and experimental images. The
supervisor skips a corrupted bundle. A missing bundle permits discovery
in `stage3/build` using the configured ARM workspace.

To create a store from known-good local builds, supply the board-tested
v5 and v4 executables explicitly. Add `--w7-server` with the tested v7 ELF
and `--w7-array-server` with the v8 ELF to include those releases
when rebuilding the store. The command verifies the build IDs,
copies the files and refuses to overwrite a different release.

```powershell
python -m ssafpga.images --save --direct-server stage2/build/w5b/ws/ssajob/build/ssajob.elf --voxel-server stage2/build/w5b/previous/ws/ssajob/build/ssajob.elf
```

On 2026-12-21 the supervisor selected the archived 8×16×16 image for
the reset model, loaded it with v5 and completed 8,192 trajectories
using a separate ARM workspace with no installed server. At T = 2 the
means of X and X² were 2.00049 and 6.02563. The archived refined voxel
image and v4 server were restored and confirmed over 10G afterward.

## Direct-lane ramps, count thresholds and observables (W5b)

The revision 3 direct images support one affine source and one state
threshold per lane. Job server v5 also evaluates count observables on
revision 1 hardware. See the [timeline implementation and checks](../docs/board_tier1.md#9-revision-3-direct-lanes)
for the supported expressions, resource reports and validation protocol.
Use the 10G build environment above and put each new image in a separate
`img_LxMx16_w5b_net` directory. Keep `image_id.txt` beside the bitstream.

```powershell
python stage2/gen_model.py stage0/models/vilar_oscillator.net 50 stage3/build/img_5x32x16_w5b_net --configurable 32 16
Push-Location stage3/build/img_5x32x16_w5b_net
vivado -mode batch -source ../../synth/build_image.tcl -tclargs 5 2 1 32
Pop-Location
python stage3/net_tl_check.py --image stage3/build/img_5x32x16_w5b_net --program --w5b --observables
```

The last command reprograms the board. It requires a v5 `ssajob.elf`
in the configured ARM workspace. It checks raw records on two lanes,
moments on all lanes and the supervisor against reset births.

## Voxel-slot lanes on the board (W6, 2026-12-19)

`img_vx4x16x16`: 4 voxel-slot lanes (lane_a at 16 × 16 × 64 slots, each with a diffusion unit:
S = 4, HM = 4, 32 tables; [../docs/voxel_lane.md](../docs/voxel_lane.md)), JTAG only, image ID
0x55A1_0410, GEOM2 bits 31:16 = 0xF.

    cd stage3/build/img_vx4x16x16 && vivado -mode batch -source ../../synth/build_image.tcl -tclargs 4 2 0 16 0xF
    python stage3/run_vboard.py --program        # then without --program

| Image | Lanes | WNS / WHS | LUT | FF | BRAM | DSP |
|---|---:|---:|---:|---:|---:|---:|
| `img_vx4x16x16` (with the thin pass, 2026-12-19) | 4 voxel | +0.048 / +0.035 ns | 160.2 k (73 %) | 132.1 k (30 %) | 347 (64 %) | 372 (41 %) |
| (before division, same day) | 4 voxel | +0.036 / +0.021 ns | 162.1 k (74 %) | 128.6 k (29 %) | 345 (63 %) | 372 (41 %) |
| `img_vx4x16x16_net` (+ 10G block, kept-RNG load, 2026-12-19) | 4 voxel | +0.001 / +0.043 ns | 169.6 k (78 %) | 136.2 k (31 %) | 414 (76 %) | 372 (41 %) |
| (first 10G build, same day) | 4 voxel | +0.032 / +0.008 ns | 165.7 k (76 %) | 137.4 k (31 %) | 426 (78 %) | 372 (41 %) |
| `img_vx4x16x16_refined_net` (banked leave maps, 2026-12-20) | 4 voxel | +0.006 / +0.026 ns | 169.5 k (78 %) | 136.1 k (31 %) | 414 (76 %) | 372 (41 %) |

**Check** ([run_vboard.py](run_vboard.py)): the four cases of stage2/sim_vtop.py, one per lane, at once
(a crowded corner, 4³ binding at 10³ and 10⁵ copies, a line of 7). They are loaded through the register
bus by host.load_voxel and recorded through the record DMA. Every record, every job's RNG state and every
barrier count is **bit-exact** against stage1/ssa_model/voxel.py on all 4 lanes. The four trajectories
take 0.54 ms of PL time.

**Growth and division (R2):** `python stage3/run_vboard.py grow1e5 growlin divide dividelin`
([results_voxel_board_r2.json](results_voxel_board_r2.json)). The lattice IR cases of stage2/sim_voxel.py
are compiled by ssafpga/lane_vx.py: barriers at equal steps of volume-scaled time, and division as the
diffusion unit's thin pass. All four are bit-exact on the board, 2.41 ms of PL time.

**Ensembles over 10G** use `-tclargs 4 2 1 16 0xF`. The original build directory is
`img_vx4x16x16_net`. Use `img_vx4x16x16_refined_net` for the new voxel build with
ID `0x55A20410` and [startup refinement](../docs/voxel_lane.md#8-startup-refinement).
Keep the generated `image_id.txt` with the bitstream. The new image passed
[four-lane board verification](../docs/voxel_lane.md#physical-zc706-verification) on 2026-12-20.
All 5,120 copied records matched, and the six-cut schedule passed the three terminal
corner means and variances at tolerance 0.20. See the [record checks](results_vx_refinement.json)
and [statistical comparison](results_vx_lin2d.jsonl). The following measurements describe the original image.

The ARM job server loops trajectories on the voxel lanes (arm/ssajob.c op 11, version 4: after a job's
first trajectory the counts go to every lane at once and LOAD_SLOT keeps each slot's RNG; PC side
ssafpga/board_vx.py). [net_vx_check.py](net_vx_check.py) checks the records of every trajectory and the
moments against voxel.py on 3 cases: bit-exact ([results_vx_ensemble.json](results_vx_ensemble.json)).
The W6 exit test (study/w6_board_check.py) logs the PL rails during the jobs with pwrmon1 on core 1 next to
the job server ([net_power.py](net_power.py)): 8.3 W running, 5.4 W idle; results in voxel_lane.md §6.

Two earlier builds of this image met timing and passed every XSIM check, but were wrong on the board.
Both causes were Vivado 2026.1 mis-synthesizing correct RTL; see the traps below and voxel_lane.md §4.2.

## Traps found on the board

- **Vivado built `t_mem`/`st_mem` as RAMs that write on every cycle**, with data =
  (write ? new : the RAM's own read of that slot a cycle earlier). A LOAD_SLOT write that the read
  had just missed was written back over with the old value. On the board, slot 0 (where every
  address tap rests when idle) intermittently kept the previous run's time and stats. RTL
  simulation cannot show this. Fix: a registered single write port in
  [../stage2/rtl/lane_a.sv](../stage2/rtl/lane_a.sv). [../stage2/check_ram_we.tcl](../stage2/check_ram_we.tcl),
  run after synthesis in both build scripts, now fails the build if any block RAM has its write
  enable tied high.
- **Vivado removed the diffusion samplers' tables** (first voxel image: no draws at all). An
  asynchronous table read fed straight into a delay line was folded into a block RAM output register,
  and constant propagation then removed the cone. Fix: register the read first.
  [../stage2/check_sampler_synth.tcl](../stage2/check_sampler_synth.tcl) now fails any build in which a
  sampler lost a memory.
- **Vivado misaligned a two-DSP product** (second voxel image: every normal-path draw wrong). It absorbed
  an operand register from outside mulp into one DSP of the cascade only. Fix: mulp is `keep_hierarchy`.
  Guard: the unit's gate-level run at the image's parameters (stage2/README.md, minutes). Look for
  `absorbed into DSP` lines that name registers from outside the multiplier.
- The standalone BSP leaves the A9 global timer stopped; `ssarun` starts it.
- The BSP startup code (`xil-crt0`) zeroes the shared global timer, on core 1 as well. `ssarun`
  therefore waits for the power monitor to report "logging" before running anything timed.
- The lanes keep their state between programs. Each program starts with `RUN = 0`, and
  `--pl-reset` also pulses FCLK_RESET0.
- **Reloading the PL with S_AXI_HP0 enabled can wedge the port.** After switching from the 24×16
  to the 32×16 image, the first DMA run wrote one record, and from then on no write response ever
  came back (`DMA_WR` stayed 0 while the FIFO filled). Neither the PL reset, a reprogram nor
  `ps7_init` cleared it; `rst -system` did. `run_board --program` now does a system reset first;
  two image switches since then, each followed by DMA runs, were clean.
- xsdb refuses reads of the PL registers unless forced: `mrd -force` (useful to read `DMA_*` from a
  hung run).

## Next

- Whole-board power: a 12 V meter (the PS rails are not on the UCD).
- Short trajectories are still drain-bound on the ARM (2.8 M records/s copying, 1–2.3 M records/s
  folding into moments): a second consumer on
  core 1, or an L2-prefetchable ring, or reducing records on the PL (per-lane histograms or sums
  instead of whole records) for studies that need only statistics.
- A per-model fast image (stage 2: a per-model Vilar lane is 11.6 k LUT against 18.0 k for a configurable 16×16 one).
