# Design space: an SSA engine on the XC7Z045

**Written:** 2026-12-14. **Status:** estimates only. No RTL has been written and no lane synthesised.
All throughputs below are predictions to be checked, following the FDFD_PE rule "check before
building". FDFD_PE's Nexys Video port was predicted at 3.5× and measured at 1.26×.

Inputs:
- [thesis_notes.md](thesis_notes.md): the SSA itself, and analytic test cases.
- [literature_survey.md](literature_survey.md): prior hardware, baselines and algorithms.
- FDFD_PE's measured board numbers: shell resources, DDR3 bandwidth, board power.

## 1. What the board offers, after the shell

| Resource | XC7Z045 | Shell (FDFD_PE, measured) | Left | Plan to use (for 200 MHz closure) |
|---|---:|---:|---:|---:|
| LUT | 218,600 | ≈ 22–25 k: 10GbE + UDP 6.0 k; MIG ≈ 9–11 k; bridge/FSM ≈ 5 k; PS DMA 1.6 k | ≈ 195 k | ≈ 150 k |
| of which LUTRAM-capable | 70,400 (4.5 Mb) | ≈ 2 k | | |
| BRAM36 | 545 (19.2 Mb) | ≈ 40: 10GbE 19.5; bridge FIFOs; PS DMA 6 | ≈ 505 | ≈ 450 (16.2 Mb) |
| DSP48E1 (25×18) | 900 | 0 | 900 | ≈ 720 |
| PL DDR3 | 1 GiB, 11.2 GB/s sequential | | | Output staging; little else (§6) |
| PS | 2 × A9 at 800 MHz, 1 GiB | | | Model loading, slow paths, on-board statistics |
| Host link | 10GbE: measured 794 MB/s reads, 421 MB/s writes | | | Model in, statistics out |

Shell figures come from `zc706_10g_echo_utilization.rpt` and `zc706_ddr_bench_utilization.rpt`
(FDFD_PE `boards/zc706/synth/reports/`) and the 0x5A370208 build notes.

**The binding difference from FDFD.** The EM solver streams 6 M unknowns per iteration and is
bound by DDR bandwidth. An SSA ensemble's working state (counts, propensities and RNG state for a
few thousand trajectories) fits on chip. **The SSA engine is bound by BRAM capacity and ports,
and by DSPs, not by DDR.** DDR3 becomes an output buffer.

## 2. Where the speed comes from, and where it can't

- **Parallelism is across trajectories.** Within one trajectory, each event depends on the previous
  one, so one trajectory advances at most one event per loop latency L. L is 30–60 cycles for any
  pipelined design here, so one trajectory runs at 3–7 M events/s at 200 MHz. That is a single CPU
  core's rate (StochKit2: 1.3–1.5 M steps/s per trajectory).
  **A single long trajectory gains nothing from this board.** The board pays off for ensembles:
  distributions, parameter sweeps and inference. GPUs have the same limit.
- **Interleaving.** A lane holds K ≥ L trajectories in flight and issues one per clock. Thomas &
  Amano 2013 used this pattern. At 200 MHz a lane gives at most 2 × 10⁸ candidates/s. An ensemble
  must have at least lanes × K trajectories (a few hundred) to fill the machine. The slots
  refill dynamically: when a trajectory reaches its end time, its slot takes the next trajectory ID,
  so long and short trajectories don't hold each other up.
- **Per-event cost is the design choice.** The direct method recomputes or updates propensities
  after every event, which costs M multiplies, or D on average (546 for BCR). RSSA does that only
  when a species leaves its interval (900 rounds in 10⁷ BCR steps). That choice decides whether DSPs
  or BRAM run out first.

## 3. Design A — ensemble direct method, recompute-all lanes (small networks)

**Pattern.** Each lane interleaves K trajectories. Each clock, one slot:
1. Reads its counts (N × 32 b, from LUTRAM).
2. Computes all M propensities in parallel.
3. Forms the prefix sums in a pipelined adder tree.
4. Takes `−ln u₁ · (1/a₀)` and selects μ by comparing `u₂ a₀` against the prefix sums.
5. Applies `s_μ` and writes back.

No dependency graph is needed. This is Thomas & Amano's trade: more operations per event in
exchange for full pipelining.

**Per-lane cost (estimates, ±50 %):**

| Part | DSP | LUT | BRAM36 |
|---|---:|---:|---:|
| Propensity units: `c_j · h_j(x)`; 24×24-bit count product + constant multiply | 2–4 per reaction (use 3) | ≈ 50 per reaction | – |
| Prefix sums + comparators + priority encoder (48-bit) | – | ≈ 100 per reaction | – |
| `−ln u` (Lee et al. 2006 style: leading zeros, shift, segmented polynomial), `1/a₀`, 64-bit time | ≈ 8 | ≈ 2 k | ≈ 3 |
| Two xoroshiro128-aox generators (no DSP); state stored per slot | – | ≈ 1.5 k | – |
| Slot state: counts, time, RNG (K ≈ 48 slots, depth < 64 so one LUTRAM column per bit) | – | ≈ 32 N + 320 | – |
| **Total** | **≈ 8 + 3M** | **≈ 4 k + 150 M + 32 N** | **≈ 3** |

**What fits** (720 DSP, 150 k LUT; 200 MHz assumed):

| Network | DSP / lane | LUT / lane | Lanes (binding resource) | Predicted aggregate events/s |
|---|---:|---:|---:|---:|
| M = 16, N = 9 (Vilar oscillator) | 56 | 6.7 k | 12 (DSP) | ≈ 2.4 × 10⁹ |
| M = 32, N = 16 | 104 | 9.3 k | 6 (DSP) | ≈ 1.2 × 10⁹ |
| M = 64, N = 32 | 200 | 14.6 k | 3 (DSP) | ≈ 0.6 × 10⁹ |
| M = 128 | 392 | 24 k | 1 (DSP) | ≈ 0.2 × 10⁹ |

- **Calibration.** Thomas & Amano reported over 10⁹ reactions/s for fewer than 64 reactions on a
  Virtex-6 SX475T, which has 2,016 DSPs (2.2× ours). Scaled by DSPs, that is about 0.45 × 10⁹ on
  this device. That is within the ±50 % of the M = 32–64 rows, so the table is plausible but not
  conservative.
- **Against the GPU bar.** Vilar & Saiz report 1.9 × 10⁹ steps/s on an RTX 6000 Ada for a 9 / 16
  oscillator. Design A matches that only at M ≲ 16–24, and only if the estimate holds. Above that the
  GPU wins on raw rate.
- **The plausible claim is energy.** The board drew 11.2 W on its FPGA-side supplies under the FDFD
  solver (7.0 W idle). That suggests about 5–20 nJ/event, against about 150 nJ/event for a 300 W GPU
  at 1.9 × 10⁹/s. The GPU figure assumes its rated power and is not measured. Both must be measured
  in the same way.
- **Where A stops.** DSPs grow with M, so above M ≈ 64–128 a recompute-all lane no longer pays. It
  does handle **low-copy-number** species (gene expression, counts 0–20) at full speed. RSSA does
  not (§4).

## 4. Design B — ensemble RSSA lanes (medium and large networks)

**Pattern** (Thanh et al. 2014; SRSSA 2015 for the shared variant). Each reaction keeps bounds
`[a_lo, a_hi]` valid while every reactant stays in its interval, for example ±10 % around the
value at the last update. Per candidate:

1. Draw u₁. Select j in proportion to `a_hi` by binary search of the cumulative-`a_hi` table:
   log₂M pipelined BRAM levels.
2. Read j's reactants and constant. Draw u₂. Accept at once if `u₂ ≤ a_lo/a_hi`; otherwise
   compute the exact `a_j` (one propensity unit) and accept if `u₂ a_hi ≤ a_j`.
3. Advance time by `−ln u₃ / a₀_hi` for every candidate, accepted or not. The firing time is then
   Erlang over the rejections, which keeps the method exact.
4. On acceptance, apply `s_j` (typically ≤ 4 species) and check each changed species against its
   interval.
5. On an exit, take the **slow path**: recompute the bounds of the reactions that use that species,
   and update the cumulative table. With a sum-tree that costs log₂M per changed reaction.

**Why it fits the device.**
- DSP cost no longer grows with M: one propensity unit plus the `−ln`/time unit, about 12 DSPs
  per lane.
- The per-event work is log₂M BRAM reads and O(1) arithmetic. The cumulative table changes only on
  the slow path, so selection reads a table that is static between updates. That is integer
  arithmetic on stored sums, easy to make bit-exact.
- Acceptance is about 65–80 % (RSSA-CR paper), so a lane delivers about 0.65–0.8 events per clock:
  130–160 M events/s at 200 MHz.

**Memory is the binding resource** (estimates):

| Structure | Size | Shared? |
|---|---|---|
| Reaction records (2 reactant IDs, constant, ≤ 4 stoichiometry entries) | ≈ 100 b × M | All lanes (read-only; replicate per 2 lanes for ports) |
| Dependency structure, **factored**: reaction → changed species, species → reactions using it | ≤ 2M × 15 b + 4M × 14 b | All lanes |
| Cumulative `a_hi` table (48 b) and `a_lo` (32 b) | 80 b × M | Per trajectory (RSSA) or per ensemble (SRSSA) |
| Species counts and intervals | ≈ 96 b × N | Per trajectory |

**The dependency graph does not limit the size.** The survey (§7.3 B, now corrected) sized BCR's
dependency graph at about 200 Mb, 10× the BRAM. That is the *expanded* reaction-to-reaction graph,
24,388 × 546 edges. Factored as above, it is ≤ 48,776 + 97,552 entries, about 2 Mb. This also
explains DSD 2015's BRAM limit: it stored the expanded graph, whose width grows with D_aver.

**What fits** (16.2 Mb of BRAM, K = 64 slots per lane):

| Network | Per-trajectory RSSA: memory per lane | Lanes | SRSSA (bounds shared): memory per lane | Lanes | Predicted events/s |
|---|---:|---:|---:|---:|---:|
| M = 256, N = 64 | 64 × (80·256 + 96·64) b ≈ 1.7 Mb | ≈ 8 (LUT ≈ 8 k each) | – | – | ≈ 1.0–1.3 × 10⁹ |
| M = 1,000, N = 300 | ≈ 7 Mb | 2 | ≈ 0.6 Mb counts + ≈ 0.3 Mb shared per pair | 12–18 (LUT-bound) | ≈ 0.3 (RSSA) to 1.5–2.5 (SRSSA) × 10⁹ |
| BCR: M = 24,388, N = 1,122 | ≈ 130 Mb | 0 | ≈ 2.3 Mb counts + ≈ 6.5 Mb shared per pair | 2 | ≈ 0.3 × 10⁹ |

- Per-trajectory RSSA stores a count and an interval per species (96 b). Under SRSSA the intervals
  are shared, so each trajectory needs only 32-bit counts.
- For BCR, a second lane pair would need another 6.5 Mb copy of the shared tables, and that does not
  fit.
- All SRSSA rows are **before** the slow-path and counts-port costs of questions 1 and 3 below. Of
  everything in this document they are the most likely to fall.

**Open questions that decide Design B.** These are to be settled in the software model before any
RTL:

> **Measured (2026-12-16, [study/README.md](../study/README.md)).**
> 1. The update storm does not happen: shared intervals make exits rarer. At K = 64, egfr_net and BCR
>    keep acceptance 0.78–0.81 with about 0.001–0.002 bound updates per event.
> 2. Low copy numbers need a minimum interval width of 0. With it, low-copy *large* networks
>    (fceri_gamma2) still collapse under shared intervals (acceptance 0.0025 at K = 64): they stay on
>    the CPU.
> 3. Still open.
> 4. The slow path can live on the ARM: about 9,000 exits/s at full rate on egfr_net, and only the
>    exiting slot waits.

1. **SRSSA's update rate at ensemble scale.** In SRSSA an interval exit by *any* trajectory updates
   the shared bounds for all of them. If each trajectory exits about 900 times per 10⁷ events, as
   RSSA-CR does on BCR, 256 trajectories trigger an update on about 2 % of events. Each update
   rewrites about 43 bounds on average (2M/N for BCR; hub species far more) at log₂M each: roughly
   15 BRAM operations per event, amortised. That would cost more than the fast path. Shared
   intervals must also cover every trajectory, so they are wider and acceptance falls. SRSSA was
   published for "many" trajectories on a CPU; whether it holds at 128–512 needs measuring.
2. **Low copy numbers.** With ±10 % intervals, a species at count 5 leaves its interval on almost
   every change. Models with many low-copy species (gene circuits) keep RSSA on its slow path.
   Measure acceptance and exit rates per benchmark model.
3. **Counts-memory ports.** Each candidate reads 2 counts and each event writes up to 4, all to one
   trajectory's slice. With dual-port BRAM that is about 1 event per 2 cycles per lane, unless
   counts are banked or replicated. This may halve the per-lane rate.
4. **The slow path's home.** Keep it in fabric (a small sequencer per lane), or hand it to an ARM
   core over AXI? Per-trajectory RSSA can stall one slot for microseconds without harm; SRSSA
   cannot.

**Against the CPU bar.** Catalyst RSSACR runs BCR to T = 15,996 in 428 s on one Xeon core. The event
count is not published, so events/s is unknown. If it is 1–5 M events/s per core, a 20-core CPU
gives 20–100 M/s, and Design B's predicted 0.3 × 10⁹ would be 3–15× that. **This is the
largest uncertainty in the document.** Stage 0 measures it.

## 5. Design C — tau-leaping / multilevel Monte Carlo (deferred)

Anderson–Higham MLMC couples cheap tau-leap paths with exact corrections to give unbiased
estimates. It is ensemble-parallel and regular. It needs pipelined Poisson or binomial samplers,
which have not been published on FPGA: a novelty, and a risk. Revisit after A or B is on the board.

## 6. Common blocks and formats

| Block | Choice | Reason |
|---|---|---|
| Uniform RNG | xoroshiro128-aox (Hanlon & Felix 2023), one jumped stream per trajectory ID, state stored in the slot | LUT-only (about 700 cells), so DSPs stay free; passes BigCrush and 32 TB of PractRand. Philox would cost about 80 DSPs per 128 bits per clock. Test streams **interleaved** in software (ThundeRiNG method). |
| `−ln u` | Leading-zero count + shift + segmented degree-2 polynomial over ≥ 48-bit u, u = 0 excluded | Lee et al. 2006 template. A 48-bit u bounds τ at 33 mean waiting times, truncated with probability 2⁻⁴⁸. |
| Counts | 32-bit unsigned, saturation flagged per trajectory | |
| Propensities | Integer `h_j` (exact) × constant mantissa, with a **per-trajectory shared exponent** for sums and selection | The same idea that fixed FDFD's stall (an exponent that can rise *and* fall). Formats to be fixed by the precision study (§7, stage 1). |
| Time | 64-bit fixed point, LSB set per model | float32 time stalls after about 2²⁴ waiting times |
| Output | Observables (a weighted sum of species, as in BioNetGen groups) sampled at fixed output times; optional on-chip histograms | See below |

**Output volume.** Output is (samples × observables × 4 B) per trajectory. At 10⁹ events/s,
10⁶ events per trajectory and 100 samples × 8 observables, that is 3.2 MB/s. The 10GbE link
reads at 794 MB/s, so output is only a problem for very short trajectories, where on-chip
histograms are the fix. Samples are staged in PL DDR3 and read in bulk with the FDFD transport.

**Board, host and ARM.**
- The PC compiles the model (SBML or BioNetGen `.net` → tables) and uploads it.
- The command FSM replaces FDFD's solver FSM behind the same UDP bridge.
- The ARM cores can run the slow path or reduce statistics on board. This is the "co-processor
  with an on-board microcontroller" of the thesis's Future Work (pp. 510–511), with the AXI DMA
  path of image 0x5A370208 already proven.

## 7. Recommended plan

| Stage | Work | Pass condition before going on |
|---|---|---|
| **0. Baselines (no board)** | Run Catalyst/JumpProcesses (Direct, SortingDirect, RSSA, RSSACR) **multi-threaded** on this PC's 20 cores, on the §6 survey models, recording **event counts** as well as wall time. Run a CUDA ensemble direct method on the RTX 4060 Ti, as FDFD_PE did. | Events/s per model for CPU (1 and 20 cores) and GPU: the bars A and B must beat |
| **1. Bit-exact model (Python + C)** | Design A and B lanes exactly as the hardware will compute them: RNG streams, `−ln u` unit, integer propensities, shared exponent, 64-bit time, slot interleaving. Validate statistically on the thesis test cases (birth–death, two-stage gene expression Fano factor, telegraph promoter, isomerisation, dimerisation) and against Catalyst on the benchmark models. Measure RSSA acceptance, exit rates and SRSSA update rates (§4 questions 1–2). | Statistics match theory and Catalyst; formats fixed; Design B's slow-path rate known. This is also the RNG and precision study the survey found missing from the literature. |
| **2. One lane, out of context** | RTL for one Design A lane at M = 16 and 64. Synthesise out of context, and compare XSIM bit-exactly with the stage 1 model. | Measured DSP/LUT/Fmax per lane within ±30 % of §3; 200 MHz met |
| **3. On the board** | Lanes behind the FDFD shell (UDP bridge, command FSM, DDR output, slot refill). Measure events/s, true statistics, and power with the board monitor (pwrmon). | Bit-exact on the board; events/s and nJ/event against stage 0 |
| **4. Design B** | RSSA (or SRSSA) lanes for M = 256 to BCR, if stage 1 says the slow path is affordable | Same, against Catalyst RSSACR on 20 cores |

**Why start with A, at small M.** It is the simplest to verify. It is directly comparable to both
the best FPGA result and the GPU bar. It exercises every common block (RNG, `−ln u`, formats, slot
refill, output path, host protocol). Design B's novelty, RSSA on an FPGA, which nobody has
published, rides on those blocks.

## 8. Decisions (made 2026-12-14)

1. **Model classes:** both, eventually. Start with one; stage 0 measures baselines for both, so
   the choice can rest on data.
2. **Approximate methods are acceptable.** Tau-leaping and MLMC (Design C) are in scope. Stage 0
   therefore also records the CPU tau-leaping baselines.
3. **The claim to aim for is energy per event.** Every baseline must be reported in joules per
   event, measured the same way on each platform:
   - CPU: RAPL package energy.
   - GPU: NVML board energy, plus the CPU package while it drives the GPU.
   - Board: the UCD90120A monitor (pwrmon), and the 12 V input where possible.
4. **The ARM cores run everything between initialisation and readout.** The PC loads the model
   and reads the results, and does nothing during a run, so the board's energy figure stands on
   its own. The ARMs therefore own:
   - slot refill and trajectory scheduling;
   - the RSSA slow path, if fabric does not take it;
   - on-board statistics.

   The board image includes the PS, as 0x5A370208 does in FDFD_PE.

   **The ARM side cannot be measured on board.** The UCD90120A monitor covers only the five
   FPGA-side supplies (FDFD_PE `board_power_measured.md`). The ARM side (VCCPINT, VCCPAUX, PS
   DDR3), the transceivers and the 12 V input are unmonitored, and pwrmon itself runs on ARM core 0.
   A believable whole-board figure therefore needs a **DC power meter on the 12 V input**, which
   was already FDFD_PE's open item 1.
   - The UCD figure stays useful as a breakdown.
   - pwrmon moves to core 1, or is dropped in favour of the meter.
   - Board idle power (7.0 W on the five supplies; whole board estimated at 16–18 W while solving)
     has to be part of the claim, not subtracted from it.

## 9. Requirements added 2026-12-15 (after stage 2)

Analysis in [model_interface.md](model_interface.md):
- **SBML input**, matching COPASI's stochastic interpretation; COPASI on the same file is the
  validation for every import. Results come back as time courses on an output grid (CSV or HDF5,
  later SED-ML and COMBINE).
- **No model is refused.** Non-mass-action rate laws, time-varying inputs, events and spatial
  models are classified and mapped to lanes, the ARM slow path or PC solvers, and the split is
  reported.
- **Automatic method selection.** Exact, tau-leap, Langevin and moment methods (MFK, Gómez-Uribe
  & Verghese 2007), at a user-set accuracy, decided at three levels: a moment pre-run at planning
  time, a per-step leap test in the lane, and per-reaction partitioning. Approximate runs are
  compared as energy per trajectory at a given accuracy.
- **Open decision:** per-model bitstreams vs a configurable lane (M_max, N_max, propensity
  programs). The next measurement is one out-of-context build of a configurable lane.
