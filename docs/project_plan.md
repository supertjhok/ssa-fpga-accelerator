# Project plan (2026-12-14): stochastic chemical kinetics on the ZC706

The original planning note, kept as written when the project started; status lines are out of date. The current plan is [work_plan.md](work_plan.md).

Goal: accelerate stochastic simulation of chemical reaction networks (Gillespie's SSA and its
exact and approximate variants) on the same Xilinx ZC706 board that runs the FDFD_PE vector EM
solver, reusing that project's board infrastructure and working methods.

**Status (2026-12-14):** started. Theory digest, literature survey and design-space estimates
written; no code yet. Next: stage 0 baselines (docs/design_space.md §7).

## Documents

| Document | What it covers |
|---|---|
| [docs/thesis_notes.md](thesis_notes.md) | The SSA theory from the 2009 thesis, read for hardware: model, CME → CLE → tau-leaping, algorithms, cost model then vs now, analytic test cases |
| [docs/literature_survey.md](literature_survey.md) | FPGA (and GPU/CPU/analog) SSA accelerators and algorithms since 2009, benchmark models, implications for this board |
| [docs/design_space.md](design_space.md) | Sizing of the candidate engines on the XC7Z045 (ensemble direct method, RSSA/SRSSA, MLMC), common blocks and formats, staged plan, open decisions |
| [refs/README.md](../refs/README.md) | Where the source documents are |

## The board

| | |
|---|---|
| FPGA | Zynq XC7Z045-2: 218,600 LUT, 437,200 FF, 900 DSP48E1, 545 BRAM36 (19.2 Mb) |
| Processor | Dual Cortex-A9, 800 MHz, 1 GiB PS DDR3 |
| PL memory | 1 GiB DDR3-1600 SODIMM, 64-bit, 12.8 GB/s pin rate (~11.2 GB/s measured by FDFD_PE) |
| Host link | 10GbE SFP+ (cage P2), UDP, board at `169.254.241.2:1234` |
| Clocking | FDFD_PE designs close at 200 MHz on the MIG `ui_clk` |

## What carries over from FDFD_PE

The FDFD_PE repository is a sibling project (private; its ZC706 work is on
branch `zc706`). These parts are board plumbing rather than EM solver and should be reused, not
rewritten:

| Function | FDFD_PE files | Notes |
|---|---|---|
| 10GbE PHY, Si5324 clock init | `boards/zc706/rtl/zc706_10g_phy_wrapper.sv`, `zc706_10g_gearbox_shim.sv`, `zc706_si5324_init.v`, `i2c_master.v`, `synth/zc706_gtx_10g.tcl` | Needs verilog-ethernet at commit `77320a9` |
| UDP request/reply framing | `rtl/fdfd_udp_stream_64_v2.sv`, the bridge's FIFO/CDC structure in `fdfd_zc706_tier4vp_bridge.sv` | The bridge follows one peer at a time (see lessons) |
| PL DDR3 (MIG) and recalibration | `synth/zc706_mig.tcl`, `rtl/fdfd_zc706_ddr_memory.sv`, `zc706_mig_cdc_bridge.sv`, `zc706_ddr_recal.sv` | |
| ARM host path (PS7 + AXI DMA speaking the PC's protocol) | `synth/zc706_ps_dma_bd.tcl`, `synth/synth_zc706_tier4vp_ps.tcl`, `boards/zc706/arm/` (`mk_xsa.tcl`, `mk_plat.py`, `pstest/`) | Image `0x5A370208` |
| Board power logging | `boards/zc706/arm/pwrmon/` | UCD90120A over PS I2C; FPGA-side supplies only |
| Programming, temperature | `synth/program_zc706.tcl`, `log_temp_zc706.tcl` | |
| PC side | `python/tools/board_run.py`, `ethernet_transport.py`, `board_images.py` | Sessions, bulk transfers, jumbo frames, image catalog |

The command FSM and solver datapath (`cmd_fsm_tier4vp.sv`, `fdfd_tier4vp_*`) are EM-specific; the
SSA core will replace them behind the same bridge.

## Lessons from FDFD_PE that apply here

- **Bit-exact first.** Every RTL block gets a fixed-point software model first; RTL must match it
  bit for bit in simulation, then on the board. For a stochastic simulator this means a software
  model that consumes the *same random-number stream* and produces the same trajectory.
- **Then statistically correct.** Separately, check ensembles against closed-form answers
  (`docs/thesis_notes.md` §5) and against an established CPU code.
- **Fair baselines.** Compare against the best multi-threaded CPU code (and a GPU), not
  single-threaded Python. FDFD_PE's early 8.7–54× claims shrank to 1.15–1.46× against 20 AVX2
  threads.
- **Check before building.** Predict the gain with a cheap model before writing RTL; FDFD_PE's
  Nexys port was estimated at 3.5× and measured 1.26×.
- **DDR3 calibration drifts with temperature.** Bit errors appear once the die warms ~7 °C above
  the temperature at calibration; recalibrate on command (`zc706_ddr_recal.sv`). Matters for any
  long, DDR-heavy run.
- **Board quirks already solved:** the 32-bit solve timer wraps every 21.47 s at 200 MHz; the
  bridge drops a peer's packets after another source has used it (restart the session with INFO);
  ARM runners must clean and invalidate the PL310 L2 after a core reset.

## Layout

```
docs/   design notes, theory digest, literature survey
refs/   pointers to source documents (no copyrighted PDFs committed)
```

Code folders (`python/`, `rtl/`, `tb/`, `synth/`, `arm/`) will be added as work starts.
