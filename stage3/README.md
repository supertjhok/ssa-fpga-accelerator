# Stage 3: the lane array on the ZC706

Ten 16×16 configurable lanes ([../stage2/rtl](../stage2/rtl)) run on the board behind an AXI4-Lite
register port. ARM core 0 runs every step from model load to readout; the PC only loads a program,
waits, and checks the results. Every result below was checked field by field against the C copy
([../stage1/c/lane_a.c](../stage1/c/lane_a.c)).

## Results (2026-12-15, image `img_10x16x16`)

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

## Image

[synth/build_image.tcl](synth/build_image.tcl): a block design with the PS7 (ZC706 preset, ARM at
800 MHz), M_AXI_GP0 → AXI interconnect → [rtl/ssa_axil.sv](rtl/ssa_axil.sv) (AXI4-Lite slave, one
transaction at a time) → `ssa_top` bus. One clock: FCLK0 at 200 MHz. Registers at 0x4000_0000
(map: [../stage2/rtl/ssa_regs.sv](../stage2/rtl/ssa_regs.sv)). No 10 GbE and no PL DDR: the PS
DDR holds the program and the results.

| WNS | LUT | Slices | DSP | BRAM | Vectorless dynamic power |
|---:|---:|---:|---:|---:|---:|
| +0.100 ns | 191.2 k (87 %) | 53.5 k (98 %) | 530 | 215 | 12.3 W (Tj 47.5 °C) |

Build, from a directory holding the size's `lane_model_pkg.sv`:

    python stage2/gen_model.py stage0/models/vilar_oscillator.net 50 stage3/build/img_10x16x16 --configurable 16 16
    cd stage3/build/img_10x16x16 && vivado -mode batch -source ../../synth/build_image.tcl -tclargs 10 2

It writes `ssa_zc706.bit` only if timing is met, and `ssa_zc706_ps7_init.tcl` for the ARM.

## ARM programs

- [arm/ssarun.c](arm/ssarun.c), core 0: interprets the bus program of
  [../stage2/host.py](../stage2/host.py) (write, read, poll, wait, mark, drain) from PS DDR, the
  same program the simulation testbench replays. Marks are global-timer stamps.
- [arm/pwrmon1.c](arm/pwrmon1.c), core 1 (AMP BSP): logs the UCD rails (adapted from FDFD_PE's
  `pwrmon.c`). Its control block and ring are mapped non-cacheable, so no cache maintenance
  crosses cores.
- Build: `vivado -mode batch -source arm/mk_xsa.tcl` in `C:/temp/ssa_arm` (PS-only platform; or
  copy FDFD's `zc706_ps.xsa`), then `vitis -s stage3/arm/mk_ssarun.py`.

## Running

    python stage3/run_board.py --size 16 16 [--program] [--refill N] [--power IDLE_S] MODEL:T[:SEED[:FIRST]] ...

The runner encodes `sim_top.build_program` (the program the simulation runs), loads it with xsdb,
waits, reads the output back and runs `sim_top.check`, so board and simulation are checked by
the same code. `--power 8` adds an 8 s idle baseline and logs power on core 1.

## Traps found on the board

- **Vivado built `t_mem`/`st_mem` as RAMs that write on every cycle**, with data =
  (write ? new : the RAM's own read of that slot a cycle earlier). A LOAD_SLOT write that the read
  had just missed was written back over with the old value. On the board, slot 0 (where every
  address tap rests when idle) intermittently kept the previous run's time and stats. RTL
  simulation cannot show this. Fix: a registered single write port in
  [../stage2/rtl/lane_a.sv](../stage2/rtl/lane_a.sv). [../stage2/check_ram_we.tcl](../stage2/check_ram_we.tcl),
  run after synthesis in both build scripts, now fails the build if any block RAM has its write
  enable tied high.
- The standalone BSP leaves the A9 global timer stopped; `ssarun` starts it.
- The BSP startup code (`xil-crt0`) zeroes the shared global timer, on core 1 as well. `ssarun`
  therefore waits for the power monitor to report "logging" before running anything timed.
- The lanes keep their state between programs. Each program starts with `RUN = 0`, and
  `--pl-reset` also pulses FCLK_RESET0.

## Next

- Whole-board power: a 12 V meter (the PS rails are not on the UCD).
- Record readout is single AXI-Lite reads by the ARM (about 20 reads per record). That is enough
  for long trajectories (Vilar: 146 k events per record), but short ones (dimerisation: 69 events)
  are drain-bound. An AXI-Stream FIFO → DMA → PS DDR path would remove the limit.
- Larger sizes (24×16, 32×16) as separate images; a per-model fast image.
