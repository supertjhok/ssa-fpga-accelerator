# Literature survey: hardware acceleration of Gillespie-type stochastic simulation (2009 to 2026)

Prepared 2026-12-14 as the starting point for an SSA accelerator on the Xilinx ZC706 (XC7Z045-2).
The pre-2009 theory baseline is summarised in [thesis_notes.md](thesis_notes.md). This document
covers what has happened since then.

## 0. Scope, method and conventions

- **Sources.** Every entry in the main tables was checked at a primary or near-primary source:
  publisher or IEEE/ACM page, PubMed/PMC, arXiv, the authors' PDF, an institutional repository,
  or Crossref/OpenAlex metadata for the abstract. Each entry is tagged by depth of reading:
  - **[FT]**: numbers read from the full text.
  - **[ABS]**: numbers read from the abstract only.
  - **[META]**: bibliographic record only.

  Anything weaker is in Section 9 (unverified).
- **Numbers.** Throughput figures are quoted as the authors report them, together with the
  baseline they used. "n.r." means not reported in the source I read.
- **Speedup claims.** Every speedup carries a fairness flag:
  - **ST**: the baseline is a single-threaded CPU code, so a multicore CPU would narrow the gap.
  - **MC**: the baseline is a multicore CPU.
  - **?**: the threading of the baseline is not stated.
- **Units are a trap in this literature.** Four different quantities are reported as "throughput":
  1. **Reaction events per second.** This is the honest metric, and it is used here as "events/s".
  2. **Clock cycles per second.** The Manolakos group's "MCycles/s" is reaction cycles × pipeline
     cycles per event, which is essentially f_clk × cores.
  3. **Propensity evaluations or updates per second.** StochSoCs' "MR/s" is reaction cycles ×
     m (for FRM) or × D_aver (for NRM).
  4. **Aggregate ensemble steps per second versus per-trajectory steps per second.**

  A new design should report events/s per trajectory and aggregate, plus wall time to simulated
  time T on the standard models in Section 6.
- **A correction to the brief.** The 2004 Nature Biotechnology FPGA paper is by Salwiński and
  **Eisenberg**, not Eskin.
- **Independent spot-check (2026-12-14, before the first commit).**
  - Bibliographic records: 24 DOIs and arXiv IDs resolved against Crossref and arXiv. All match
    the stated title, authors, year and venue. Checked: Thomas & Amano 2013; DSD 2015; StochSoCs
    (DOI and arXiv); Hazapis & Manolakos 2011; Salwiński & Eisenberg 2004; Vilar & Saiz 2026; RSSA
    2014, 2015 and 2016; RSSA-CR 2017; Slepoy 2008; Anderson & Higham 2012; Catalyst 2023;
    StochKit2; ThundeRiNG; Hanlon & Felix 2023; Lee et al. 2006; Salmon et al. 2011; Woo/Kim
    TBioCAS 2018 ×2; Medley 2020; Kang 2025; DiSH 2018; and the two 2025 arXiv preprints.
  - Load-bearing numbers re-read at source:
    - Thomas & Amano: >10⁹ steps/s for fewer than 64 reactions; about 70× vs an 8-way parallel
      SimBiology on an i7 (full text, 2026-12-17).
    - Vilar & Saiz: 1.9×10⁹ steps/s; 1.37–2.30×10⁹ at 10⁵ trajectories; about 4×10⁶ at 100
      (full text, Europe PMC).
    - DSD 2015, Tables I–II (full text): L_RC = 97 cycles, 2.04–2.10 M events/s per core;
      ASYN 30.47 M events/s on 16 cores; 35.67× vs COPASI; BRAM limits of 16 and 2 cores.
    - RSSA-CR: 900 propensity-update rounds in 10⁷ BCR steps; 8.5× / 200×; about 65% acceptance
      (full text).
    - Catalyst benchmark JSONs: the §3.3 values; units corrected there.

---

## 1. FPGA SSA accelerators, chronologically

### 1.1 Pre-2009 baseline (brief)

| Year | Authors, title, venue | DOI / URL | Device | Algorithm | Parallelism | Numbers | RNG | Model size | Reported speed-up (baseline) | Mapping |
|---|---|---|---|---|---|---|---|---|---|---|
| 2004 | Keane, Bradley, Ebeling, "A compiled accelerator for biological cell signaling simulations", ACM FPGA'04, pp. 233–241 [ABS] | 10.1145/968280.968313 | n.r. (abstract) | An "alternative algorithm" to Gillespie that exposes fine-grained parallelism. Later theses describe it as an approximation. | Within one trajectory | n.r. | n.r. | n.r. | 20× vs "a competing general purpose CPU" (?) | Compiled per model, reaction system → Verilog |
| 2004 | Salwiński, Eisenberg, "In silico simulation of biological network dynamics", Nat. Biotechnol. 22:1017–1019 [FT] | 10.1038/nbt991 | Xilinx Spartan-II-200 (Digilent D2), about 100 MHz | Fixed-time-step probabilistic approximation, **not** exact SSA. Each clock, LFSR draws are compared against counts; time step chosen to bound conflict errors. | One circuit per reaction, all in parallel | 16-bit counters and registers | 16-bit LFSRs, one per reactant and one per rate constant | Up to about 500 reactions per chip (claimed); demo is Kierzek lac model, 11 reactions / 12 species | "At least an order of magnitude" vs CPU Gillespie (?) | Synthesised per model |
| 2004 | Yoshimi, Osana, Fukushima, Amano, "Stochastic simulation for biochemical reactions on FPGA", FPL 2004, LNCS 3203 [ABS via search] | 10.1007/978-3-540-30117-2_13 | ReCSiP board | Gillespie SSA | n.r. | n.r. | n.r. | Lotka system | 105.13× vs Athlon XP 2800+ (?) | n.r. |
| 2005 | Osana et al., "An FPGA-based, multi-model simulation method for biochemical systems", IPDPS 2005 [ABS] | 10.1109/IPDPS.2005.103 | ReCSiP, XC2VP70 | Multi-model rate-law solver (ODE-oriented, not SSA) | Scheduled pipelines | Floating point | – | SBML models | >20× vs Pentium III 1.13 GHz (?) | Circuit and schedule generated per SBML model |
| 2005 | Yoshimi et al., "The design of scalable stochastic biochemical simulator on FPGA", FPT 2005 [ABS] | 10.1109/FPT.2005.1568590 | Virtex-II Pro | NRM | n.r. | n.r. | n.r. | "Small reaction system" | 17.1× vs Xeon 2.40 GHz (?) | n.r. |
| 2005 | Thurmon, "Reconfigurable hardware acceleration of exact stochastic simulation", MS thesis, Univ. Tennessee (advisor G. D. Peterson) [ABS] | https://trace.tennessee.edu/utk_gradthes/2550 | Reconfigurable computing platform | Exact SSA (FRM / DM discussed) | n.r. | n.r. | n.r. | Generic | About 1.5× vs sequential software | **Generic / runtime-loaded**, explicitly to avoid per-model resynthesis |
| 2006 | Yoshimi et al., "An FPGA implementation of high throughput stochastic simulator for large-scale biochemical systems", FPL 2006 [ABS] | 10.1109/FPL.2006.311218 | ReCSiP-2 | **FRM** | Deeply pipelined FP units fed back-to-back, plus multiple simulators in parallel | Floating point | n.r. | "Large-scale"; up to 1023 reactions per a thesis snippet (unverified) | About 80× vs Xeon 2.80 GHz (?) | n.r. |
| 2007 | Yoshimi et al., "FPGA implementation of a data-driven stochastic biochemical simulator with the Next Reaction Method", FPL 2007 [ABS] | 10.1109/FPL.2007.4380656 | n.r. | NRM | Data-driven multithreading over an interconnection network | n.r. | n.r. | Scalable | About 8× vs Xeon 2.80 GHz (?) | n.r. |
| 2007 | Yoshimi et al., "A framework for implementing a network-based stochastic biochemical simulator on an FPGA", FPT 2007 [ABS] | 10.1109/FPT.2007.4439249 | n.r. | NRM | Independent modules and configurable network, multithreaded | n.r. | n.r. | n.r. | 3.6× vs "general purpose processors" (?) | n.r. |
| 2008 | Yoshimi et al., "Practical implementation of a network-based stochastic biochemical simulation system on an FPGA", FPL 2008, pp. 663–666 [ABS] | 10.1109/FPL.2008.4630034 | "Middle-range FPGA" | NRM. Data structures (TPUs) separated from compute (TSUs), multi-thread. | Thread-level | n.r. | n.r. | Up to about 1K reactions (per DSD 2015) | 5.38× vs Core 2 Quad Q6600 2.40 GHz (?) | n.r. |
| 2008 | Macchiarulo, "A massively parallel implementation of Gillespie algorithm on FPGAs", IEEE EMBC 2008 [ABS] | 10.1109/IEMBS.2008.4649413 | n.r. | "Gillespie", direct mapping to hardware. "Time steps" wording suggests a step-based scheme; not verified. | Massively parallel, per reaction | n.r. | n.r. | 1,000 to 10,000 reactions targeted | "100 million time steps per second" at 1000 reactions; preliminary | Retargetable HDL **auto-generated per model** |

**Take-aways from the pre-2009 era.**
- Most designs were synthesised per model. The early "order of magnitude" wins came either from
  approximate fixed-time-step schemes (Salwiński; probably Keane) or from comparisons against a
  single CPU thread.
- The Japanese ReCSiP line (Keio, Amano/Osana/Yoshimi) found that the NRM's priority queue and
  dependency-graph traffic is hard to scale on FPGA. Their NRM speedups (3.6–8×) are far smaller
  than their FRM ones (about 80×).

### 1.2 Since 2009

| Year | Authors, title, venue | DOI / URL | Device, clock | Algorithm | Parallelism | Number format | RNG | Model size | Reported throughput (events/s unless noted) | Speed-up (baseline, fairness) | Mapping |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 2010 | Vanguri, "An FPGA based implementation of the exact stochastic simulation algorithm", MS thesis, Univ. Tennessee [ABS] | https://trace.tennessee.edu/utk_gradthes/837 | n.r. in abstract | Exact SSA | n.r. | n.r. | n.r. | n.r. | n.r. | "Speedup over software" | **Generic simulator, not resynthesised per model** |
| 2011 | Hazapis, Manolakos, "Scalable FRM-SSA SoC design for the simulation of networks with thousands of biochemical reactions in real time", FPL 2011, pp. 459–463 [ABS] | 10.1109/FPL.2011.90 | Virtex-5 and Altera Cyclone III, ≤180 MHz | **FRM** | N ≤ 8 PEs share the reaction set of one trajectory (within-trajectory), with a min-reduction tree | n.r. | n.r. | m ≤ 4096 reactions | Linear scaling with PEs claimed; absolute n.r. in abstract | ">2 orders of magnitude" vs Core 2 / i7 >2 GHz (?) | Parametric IP; model loaded at run time within the synthesised m bound |
| 2012 | Hazapis, Logaras, Manolakos, "A soft IP core generating SoCs for the efficient stochastic simulation of large biomolecular networks using FPGAs", IEEE ICECS 2012 [ABS] | 10.1109/ICECS.2012.6463795 | Virtex-5 | FRM | N ≤ 8 PEs | n.r. | n.r. | m ≤ 16K reactions | In "Mega-Reactions/s", which is not events/s (see §0) | Up to 2 orders vs "well known software simulators" (?) | Parametric VHDL; host via serial (control) and Ethernet (data) |
| 2013 | Thomas, Amano, "A fully pipelined FPGA architecture for stochastic simulation of chemical systems", FPL 2013, pp. 1–7 [FT] | 10.1109/FPL.2013.6645506 | Virtex-6 SX475T in a Maxeler MaxStation; ISE 13.4, unconstrained low-effort P&R, post-PAR "rarely" above 150 MHz (about 140 MHz at 15 instances) | Exact; FRM/NRM hybrid: unordered array of per-reaction next times, K update engines, an N:1 minimum tree, one step per cycle per instance. Reactions with more than K dependents take extra "virtual reaction" passes. (DSD 2015's "one update engine per reaction channel" is not what the paper describes.) | **Ensemble interleaving** (C-slow, up to 64 trajectories in LUT-RAM) plus R replicated instances (R = 15 at N = 30, 4 at N = 254) | Single-precision FP waiting times; fixed-point absolute time | Exponential RNG of Thomas & Luk, FPL 2008 | N ≤ 254 (linear ring N = M; heat shock 23 rx / 16 sp) | **> 1 × 10⁹ steps/s** for < 64 reactions, > 10⁸ at N = 254. Steps/s = clock × R (Table 1), counted from the clock, not measured; equals events/s when no virtual passes occur. | About 70× (N < 63), ≥ 20× above, vs MATLAB SimBiology running 8 simulations in parallel on a 3.4 GHz Core i7 (MC); 13–31× vs ReCSiP on the same Virtex-2 Pro | Generic; model loaded at run time through a register interface. Output = per-species sums at chosen time points (means). No power reported. |
| 2015 | Koutsouradis, Provelengios, Kouskoumvekakis, Manolakos, "Scalable FPGA accelerator of the NRM algorithm for efficient stochastic simulation of large-scale biochemical reaction networks", Euromicro DSD 2015, pp. 583–590 [FT] | 10.1109/DSD.2015.53 ; PDF https://repository-edulll.ekt.gr/edulll/retrieve/10884/1981_StochSoCs_3828_NRM_Paper_DSD_2015.pdf | Kintex-7 **XC7K325T-2** (203,800 LUT, 445 BRAM36, 840 DSP), 200 MHz | **NRM** with dependency graph; a "comparator tree" (CoT) replaces the indexed priority queue; per-event latency depends on D_aver, not m | **Many independent NRM cores** (one trajectory each) on a star NoC: ensemble | **IEEE-754 single precision** throughout (FP IP cores) | **Mersenne Twister per core**; 6 cycles to uniform, 20 cycles for the log | m ≤ 4096. BRAM-limited: 16 cores at n = m = 256, D_aver = 16; only 2 cores at m = n = 4096, D_aver = 96 | Per core about 2.04–2.10 M events/s (LCS, m = 512–4096, D_aver = 4; 97 clock cycles per event). ASYN model (BIOMD0000000559; m = 136, n = 90, D_aver = 16), 16 cores: **30.47 M events/s** (about 108 cycles per event). Their "3290 MCycles/s" is clock cycles. | 35.67× vs **COPASI single-threaded** on i7-4790K 4.4 GHz (ST) | Parametric IP; model data broadcast at initialisation (runtime-loaded within bounds) |
| 2015 | Kouskoumvekakis, Soudris, Manolakos, "Many-core CPUs can deliver scalable performance to stochastic simulations of large-scale biochemical reaction networks", HPCS 2015 [ABS] | 10.1109/HPCSim.2015.7237084 | Intel SCC (48 cores) and Core i7 (CPU) | FRM | Ensemble and within-trajectory | – | – | Large | – | Software counterpart, used as a baseline in 2017 | – |
| 2017 | Manolakos, Kouskoumvekakis, "StochSoCs: high performance biocomputing simulations for large scale systems biology", HPCS 2017, pp. 921–928 [FT] | 10.1109/HPCS.2017.156 ; arXiv 1710.09879 | FRM SoC: up to 32 cores at 180 MHz. NRM SoC: 16 cores at 160–190 MHz (Kintex-7 class). | FRM and NRM | FRM: within-trajectory (SSIP). NRM: ensemble (MSIP). | Single precision (per DSD) | MT (per DSD) | LCSE m = 512–4096 (2nd/3rd order); m = 2K for NRM | **FRM, 32 cores: 0.79–1.28 M events/s.** **NRM, 16 cores: 13.4–25.4 M events/s** (m = 2K, D_aver = 20–97). For comparison: 8-core i7-5960X 0.47–1.65 M events/s; COPASI serial 0.03–0.16 M events/s. | NRM: 161–428× vs **COPASI 1 core** (ST); about 8–28× vs their own 8-thread CPU code (MC; my ratio from their table) | SBML submitted via the WebStoch web service; parsed and dispatched to FPGA/CPU workers |
| 2016 | Woo, "Fast simulation of stochastic biochemical reaction networks on cytomorphic chips", MIT PhD thesis [META] | https://dspace.mit.edu/handle/1721.1/107292 | Analog BiCMOS chips with an FPGA controller | Analog emulation (see §5) | – | – | – | – | – | – | – |
| 2018 | Gilboy, Sayed, Sundaram, Bocan, Miškov-Živanov, "A faster DiSH: hardware implementation of a discrete cell signaling network simulator", ISCAS 2018 [ABS] | 10.1109/ISCAS.2018.8350960 | FPGA | Discrete (logical) stochastic update, **not** SSA | – | – | New random update-index generators; notes prior hardware simulators "suffered from inaccuracies due to poor random number generation" | – | n.r. | "Improved runtimes" | – |
| 2019 | Le Thanh, Lobato-Dauzier, Khoyratee, Beaubois, Fujii, Genot, "Low power and massively parallel simulation of oscillatory biochemical networks on FPGA", BioCAS 2019 [ABS] | 10.1109/BIOCAS.2019.8919020 | FPGA | **Deterministic ODE** (predator–prey DNA oscillator), not SSA | Parameter sweeps | – | – | 1 small network | n.r. | – | – |
| 2025 | Fatime, Waqas, "Electronic modeling of biochemical pathways on reconfigurable computing platform", AIMS Bioengineering [ABS] | 10.3934/bioeng.2025020 | FPGA, FP32 IP | **ODE**, not SSA | – | Single precision | – | 3-gene repressive circuit | – | 5× vs software | – |

Adjacent, non-FPGA: Marr and Hasler (2014) ran a Gillespie-style simulation on a **field-programmable
analog array**, using thermal-noise Bernoulli trials to generate exponential waiting times. They
claim more than 127× over software ([10.3389/fnins.2014.00086](https://doi.org/10.3389/fnins.2014.00086)). See §5.

### 1.3 What the FPGA record shows

1. **The FPGA SSA literature effectively stops in 2017.** Searches of IEEE Xplore, ACM, OpenAlex
   and arXiv (December 2026) turned up no peer-reviewed FPGA SSA, tau-leap or RDME accelerator
   after StochSoCs (HPCS 2017).
   - The FPGA biochemistry papers after 2017 are ODE or logical simulators.
   - None of the pre-2017 FPGA work uses RSSA, composition–rejection, partial propensities,
     tau-leaping, delays or spatial methods.
   - None uses an HLS flow, a Zynq-class SoC, or a modern RNG (Philox/xoshiro).

   This leaves a clear and citable gap.
2. **Two architectural schools exist.**
   - **Within-trajectory parallelism.** FRM SoCs (Hazapis/Manolakos) and the ReCSiP NRM network.
     These scale poorly: the FRM SoC loses efficiency beyond 16 cores because of the O(log C)
     min-reduction tree, and the NRM network is limited by interconnect Fmax.
   - **Ensemble (trajectory) parallelism.** Thomas & Amano 2013 interleave instances through a
     deep pipeline; the DSD 2015/StochSoCs NRM uses independent cores. Ensemble parallelism wins
     on throughput. The best reported figure (>1 G events/s, Thomas & Amano) is limited to fewer
     than 64 reactions.
3. **Large-model FPGA work is BRAM-bound.**
   - DSD 2015 fits m = 4096 only with 2 cores, because the dependency-graph table width grows with
     D_aver and the CoT leaves double with every doubling of m.
   - Even then, per-core event rate is about 2 M events/s at 200 MHz: about 97 clock cycles per
     event, from a serial FP datapath. A good single CPU core running RSSA/Direct on a small model
     is in the same range (§3).
4. **Speedup baselines are mostly unfair.** Nearly every FPGA paper compares against
   single-threaded software (COPASI, or an unspecified "Xeon/Athlon" run). StochSoCs 2017 is the
   only FPGA paper that also reports an 8-core CPU code: its 16-core NRM SoC beat the 8-core i7 by
   about 8–28×. No FPGA paper compares against a GPU or against modern CPU algorithms
   (RSSA/RSSA-CR, Catalyst/JumpProcesses).
5. **Number formats.** The reported formats are:
   - 16-bit integers (Salwiński).
   - Deeply pipelined floating point (ReCSiP line).
   - IEEE single precision everywhere (Manolakos group).

   Nobody published an error analysis of fixed-point propensities, or of single-precision time
   accumulation over 10⁹-event runs.
6. **Model mapping.** The field moved from per-model synthesis (Keane, Salwiński, Macchiarulo,
   ReCSiP) to runtime-loaded parametric cores (Thurmon, Vanguri, Manolakos), at a large
   performance cost. Thomas & Amano's fully pipelined design is the highest-throughput point, but
   it is bounded by size.

---

## 2. Hardware random-number generation for SSA

### 2.1 Uniform generators

| Generator | Key reference | DOI / URL | FPGA evidence | Quality |
|---|---|---|---|---|
| Plain LFSR | used by Salwiński & Eisenberg 2004 | 10.1038/nbt991 | Trivial cost | All LFSR/GFSR generators fail TestU01 linear-complexity and matrix-rank tests (L'Ecuyer & Simard, TestU01 report G-2006-69, https://www.gerad.ca/papers/G-2006-69.pdf). The Cornell ECE5760 FPGA chemistry project reports strong serial correlation from overlapping LFSR words (https://people.ece.cornell.edu/land/courses/ece5760/Chemical_Simulation/; course page, not peer-reviewed). |
| Combined Tausworthe (taus88, LFSR113/258) | L'Ecuyer, Math. Comp. 65:203–213 (1996); Math. Comp. 68:261–269 (1999) | 10.1090/S0025-5718-96-00696-5 ; 10.1090/S0025-5718-99-01039-X | Lee, Villasenor, Luk, Leong, IEEE TC 55(6):659–671 (2006), 10.1109/TC.2006.81 [FT]: taus88 chosen as fast and small; 32 bits/clock, period 2⁸⁸ | Still F2-linear (fails linear-complexity tests) |
| LUT-OPT / LUT-SR | Thomas & Luk, J. VLSI Signal Proc. 47:77–92 (2007), 10.1007/s11265-006-0014-9; FPGA'08 10.1145/1344671.1344706 [ABS]; FPL 2010 10.1109/FPL.2010.25; IEEE TVLSI 21(4):761–770 (2013) 10.1109/TVLSI.2012.2194171 [ABS] | as listed | FPGA'08: 1 BRAM + 41 slices, 48 Gb/s at 550 MHz on Virtex-5 [ABS]. LUT-SR uses LUT-as-shift-register taps and comes with VHDL generators. | Independent ThundeRiNG test [FT]: LUT-SR has 2 BigCrush failures and fails PractRand at 16 MB when streams are interleaved |
| Mersenne Twister MT19937 | Matsumoto & Nishimura, ACM TOMACS 8:3–30 (1998) | 10.1145/272991.272995 | Tian & Benkrid, AHS 2009, 10.1109/AHS.2009.11 [ABS]: Virtex-4, 26.13 G samples/s. Dalal & Stefan, FPGA'08, 10.1145/1344671.1344707 [FT]: 350 MHz, 22.4 Gb/s, with jump-ahead sub-streams. Used per core in DSD 2015. | Fails only the two linear-complexity tests of BigCrush (TestU01 [FT]). Large state (19,937 bits) costs a BRAM per stream. |
| WELL | Panneton, L'Ecuyer, Matsumoto, ACM TOMS 32:1–16 (2006) | 10.1145/1132973.1132974 | – | Better equidistribution than MT; still fails linear complexity |
| xoroshiro / xoshiro | Blackman & Vigna, ACM TOMS 47(4) (2021) | 10.1145/3460772 ; https://prng.di.unimi.it/ | Hanlon & Felix (Graphcore), IEEE TC 72(5):1518–1524 (2023), 10.1109/TC.2022.3204226 [FT]: xoroshiro128+ costs 1,237 cells; the new "aox" scrambler costs 684 cells at logic depth 4 | `+` variants fail low-bit linear tests. `aox` and `**` pass BigCrush and 32 TB of PractRand. Constant-time jump() gives per-trajectory streams. |
| PCG | O'Neill, HMC-CS-2014-0905 (2014) | https://pcg-random.org/pdf/hmc-cs-2014-0905.pdf | No FPGA paper found | Passes BigCrush as a single stream. ThundeRiNG found 105 BigCrush failures when multistream PCG streams are interleaved. |
| Counter-based Philox / Threefry | Salmon, Moraes, Dror, Shaw, "Parallel random numbers: as easy as 1, 2, 3", SC'11 [FT] | 10.1145/2063384.2063405 | No peer-reviewed Xilinx resource report. Philox-4×32 is built from 32×32→64 multiplies, which map to DSP48s. | Philox-4×32-10 and Threefry pass Small/Crush/BigCrush. Key = stream ID and counter = step gives 2⁶⁴ independent streams with no stored state. |
| ThundeRiNG (shared-root LCG + per-stream xorshift decorrelation) | Tan, Chen, Chen, He, Wong, ICS'21, pp. 115–126 [FT] | 10.1145/3447818.3461664 ; arXiv 2105.09578 | Alveo U250: 2,048 streams at 355 MHz, 0.5% DSP, 0 BRAM, 655 G samples/s | Passes BigCrush and >8 TB PractRand both within a stream and across interleaved streams |
| MIXMAX | Barbone et al., EPJ Web Conf. 295:11010 (2024) [ABS] | 10.1051/epjconf/202429511010 | UltraScale+: 50% fewer LUTs than a 32-bit MT | Parallel-stream seeding by design |

**Parallel streams.** An ensemble design needs one provably independent stream per trajectory.
There are three ways to get one:
- Key-indexed counter-based generators (Philox).
- Jump-ahead: polynomial jump for MT/WELL (Haramoto et al., INFORMS J. Comput. 20:385–390 (2008),
  10.1287/ijoc.1070.0251), or xoshiro jump().
- A ThundeRiNG-style decorrelated multistream.

Streams must be tested **interleaved**, not only individually (ThundeRiNG method).

### 2.2 Exponential variates and −ln U in hardware

| Topic | Reference | DOI | Key facts |
|---|---|---|---|
| ICDF by hierarchical piecewise polynomials | Cheung, Lee, Luk, Villasenor, IEEE TVLSI 15(8):952–962 (2007) [ABS] | 10.1109/TVLSI.2007.900748 | Uniform plus power-of-two segmentation; analytic 1-ulp error bound. Gaussian example: 487 slices, 2 BRAM, 2 DSP, 371 MHz, 1 sample/clock (Virtex-4). |
| Piecewise-linear arbitrary distributions | Thomas & Luk, IET Comput. Digit. Tech. 1(4):312–321 (2007) [ABS] | 10.1049/iet-cdt:20060188 | Table lookup + comparison + subtract per sample. The distribution can be reloaded at run time in about 1000 cycles. |
| Hardware −ln(u) inside Box–Muller | Lee et al., IEEE TC 55(6) (2006) [FT] | 10.1109/TC.2006.81 | 48-bit u. Range reduction by leading-zero detector + barrel shifter, then degree-1 polynomial over 64 segments. Whole generator: 1,452 slices, 3 BRAM, 12 DSP, 375 MHz. **The best template for an SSA τ unit.** |
| Floating-point-format uniform for ICDF tails | de Schryver et al., ReConFig 2010 [ABS] | 10.1109/ReConFig.2010.20 | Exponent taken from leading zeros, giving better tail resolution; up to 48% fewer slices |
| FP log / exp operators | Detrey, de Dinechin, Pujol, ARITH-18 (2007) [FT]; de Dinechin & Pasca, FPT 2010 [ABS] | https://www.lirmm.fr/arith18/papers/DetreyDinechinPujol.pdf ; 10.1109/FPT.2010.5681764 | FloPoCo-generated, faithfully rounded. SP exp: 1 DSP + 18 Kb + 392 slices (Virtex-4). |
| Methodology survey | Thomas, Luk, Leong, Villasenor, ACM Comput. Surv. 39(4) art. 11 (2007) [FT] | 10.1145/1287620.1287622 | A 32-bit scaled uniform caps ICDF Gaussian tails at 6.2σ (64-bit: 9.1σ). Tail tests force samples into the tail by filtering the uniforms. |
| FP uniforms by integer division | Goualard, ICCS 2020 [FT] | 10.1007/978-3-030-50417-5_2 | Division reaches under 0.2% of the binary64 floats in [0,1) and biases rounding |
| Exponential-specific FPGA generator | Ould Bachir, Sawan, Brault, CCECE 2008 [ABS] | 10.1109/CCECE.2008.4564770 | Decision-tree method, 375 MHz on Virtex-II Pro |

**Derived for SSA (my arithmetic, not a published result).**
- With a w-bit fixed-point U ∈ (0,1], −ln U ≤ w·ln 2. That is 22.2 mean waiting times at w = 32
  and 33.3 at w = 48. Beyond that the distribution is truncated, with probability about 2⁻ʷ.
- The tail is also coarsely quantised. Adjacent values near U = k·2⁻ʷ differ by ln((k+1)/k), which
  is 0.69 mean waiting times at k = 1.
- In direct-method selection with r₂·a₀, a channel with a_j/a₀ ≲ 2⁻ʷ is mis-weighted.

  Rare slow channels matter in bistable and gene-expression models, so the selection uniform must
  be at least as wide as the propensity dynamic range.

### 2.3 Quality testing and relevance to SSA correctness

- **TestU01** (L'Ecuyer & Simard, ACM TOMS 33(4) art. 22 (2007),
  [10.1145/1268776.1268777](https://doi.org/10.1145/1268776.1268777)) [FT].
  - Batteries: SmallCrush, Crush (about 2³⁵ numbers) and BigCrush (about 2³⁸ numbers).
  - Bit-stream batteries (Rabbit, Alphabit) suit FPGA bit outputs.
  - MT19937 and WELL fail only the linear-complexity tests; LFSRs fail more.
- **PractRand** (https://pracrand.sourceforge.net/): the stronger long-range test, run to TB scale.
  **Dieharder** (https://webhome.phy.duke.edu/~rgb/General/dieharder.php) is weaker evidence: its
  own docs flag some tests as suspect.
- **Evidence that RNG quality affects SSA.**
  - I found **no paper quantifying SSA bias from a specific RNG or uniform resolution**. That is
    an open, publishable item.
  - The only direct statement found is from the DiSH hardware paper (ISCAS 2018,
    10.1109/ISCAS.2018.8350960). It attributes inaccuracies in prior hardware biological simulators
    to poor RNG.
  - Generic Monte-Carlo precedent: Salmon et al. note that RNG defects have caused demonstrably
    incorrect simulation results (the Ising-model case).
- **A related trick.** Yates & Klingbeil, "Recycling random numbers in the stochastic simulation
  algorithm", J. Chem. Phys. 138:094103 (2013), [10.1063/1.4792207](https://doi.org/10.1063/1.4792207)
  [ABS], reuse one uniform for both τ and channel selection. This halves RNG bandwidth, but it
  couples the two draws and therefore needs care.

### 2.4 RNGs in the FPGA SSA accelerators

| Design | RNG used |
|---|---|
| Salwiński 2004 | 16-bit LFSRs |
| DSD 2015 / StochSoCs | MT19937 per core plus a 20-cycle FP log |
| Thomas & Amano 2013 | Exponential generator of Thomas & Luk, FPL 2008 (Bernoulli variates) |
| Everyone else (Keane, Yoshimi/Osana, Hazapis, Macchiarulo) | Not stated in the abstracts read |

None of these papers reports TestU01 results for the generator as integrated, or tests across
interleaved streams.

---

## 3. Competing baselines a new design must beat

### 3.1 GPU SSA and tau-leaping

| Year | Paper | DOI | GPU (CPU baseline) | Algorithm, parallelism | Models | Reported result | Fair? |
|---|---|---|---|---|---|---|---|
| 2010 | Li & Petzold, "Efficient parallelization of the SSA for chemically reacting systems on the GPU", IJHPCA 24(2):107 [FT] | 10.1177/1094342009106066 | GeForce 8800 GTX (1 core of Core 2 Duo E6700) | DM, one trajectory per thread; propensities in shared memory | Decay-dimerization (3 sp / 4 rx); spatial grids up to 404 sp / 2,404 rx | About 200× at 30–40k realizations; about 50× on a 100×100 grid | ST |
| 2011 | Klingbeil, Erban, Giles, Maini, "STOCHSIMGPU", Bioinformatics 27(8):1170 [FT] | 10.1093/bioinformatics/btr068 | NVIDIA (sequential CPU NRM) | DM, LDM and NRM; ensemble | Several | About 85× vs sequential NRM | ST |
| 2011 | Zhou, Liepe, Sheng, Stumpf, Barnes, "GPU accelerated biochemical network simulation" (cuda-sim), Bioinformatics 27(6):874 [FT] | 10.1093/bioinformatics/btr015 | Tesla C2050 (1 core of i7-975) | DM with MT per thread; ensemble | p53–Mdm2 (3 / 6) | 12× for Gillespie (vs 367× for SDE) | ST |
| 2012 | Klingbeil et al., "Fat versus thin threading approach on GPUs", IEEE TPDS 23(2):280 [FT] | 10.1109/TPDS.2011.157 | GTX 260 (Core 2 Duo 6420) | Fat vs thin threads, ensemble | Dimerization, Oregonator, lac operon, circadian, fully connected | Figures only; thin threads win at 16–24 reactions | ST |
| 2012 | Komarov & D'Souza, "Accelerating the Gillespie exact SSA using hybrid parallel execution on GPUs" (GPU-ODM), PLoS ONE 7:e46693 [FT] | 10.1371/journal.pone.0046693 | GTX 480 (serial ODM/CR/SPDM/PSSA-CR) | ODM; **one trajectory per warp** (within) plus warps across trajectories | Cyclic chain to N = 50k; colloidal aggregation N = 252; random 1024/1024 | 8–120× overall; about 10× vs PSSA-CR, 8× vs SPDM, 26× vs CR | ST (CR on 4 cores gave <4×) |
| 2012 | Komarov, D'Souza, Tapia, "Accelerating the Gillespie τ-leaping method using GPUs", PLoS ONE 7:e37370 [FT] | 10.1371/journal.pone.0037370 | GTX 480 (StochKit on i7-930) | Tau-leap, fine-grained within one run | Synthetic N = M networks | >60× compute only (>600× including StochKit setup); break-even about 10³ channels | ST implied |
| 2014 | Nobile, Cazzaniga, Besozzi, Pescini, Mauri, "cuTauLeaping", PLoS ONE 9:e91963 [FT] | 10.1371/journal.pone.0091963 | GTX 590 (COPASI 4.8, single-threaded, i7-2600) | Cao 2006 tau-leap, one simulation per thread, MRG32k3a | Michaelis–Menten (4 / 3); prokaryotic gene; Schlögl; Ras/cAMP/PKA | Up to 961× (gene network); Schlögl sweep 34.9 s vs 1013.5 s; CPU wins below about 100 simulations | ST |
| 2015 | Sumiyoshi, Hirata, Hiroi, Funahashi, Front. Physiol. 6:42 [FT] | 10.3389/fphys.2015.00042 | Tesla C1060 (sequential C, i7 2.8 GHz) | DM; coarse, fine and hybrid | Decay-dimer; gene models 8–256 rx | 16× (hybrid, 10k runs); about 130× (8 rx); about 74× (256 rx) | ST |
| 2020 | Pino, Prugger, Lubbock, Harris, Lopez, "Accelerated simulations of chemical reaction systems using the SSA on GPUs" (PySB GPU_SSA), bioRxiv [ABS] | 10.1101/2020.02.14.948612 | CUDA/OpenCL (BioNetGen 1-core; **StochKit multicore**) | DM, ensemble | n.r. here | Multicore StochKit is faster below about 1024 simulations | MC (partly) |
| 2025 | Kang, "Evaluation of GPU-accelerated edge platforms for stochastic simulations", Mathematics 13(20):3305 [FT] | 10.3390/math13203305 | Jetson Xavier NX / Orin Nano / Orin NX; RTX 3080 reference | DM, 2¹⁴–2²⁰ trajectories | Reversible isomerization (3 / 3), about 2.38M iterations per trajectory | 2²⁰ trajectories: 42–66 s on Jetsons, 17.15 s on RTX 3080 | No CPU baseline |
| 2026 | Vilar & Saiz, "Exact discrete stochastic simulation with deep-learning-scale gradient optimization", Adv. Sci. 13(52):e76297 [FT] | 10.1002/advs.76297 ; PMC13353176 | RTX 6000 Ada, TensorFlow/XLA | Exact Gillespie via Gumbel-max, vectorised ensemble (plus differentiable backward pass) | Genetic oscillator, 9 sp / 16 rx | **1.37–2.30 × 10⁹ steps/s aggregate at 10⁵ trajectories** (headline 1.9 × 10⁹); about 4 × 10⁶ steps/s at 100 trajectories | Compared with a cited 1.3–1.5 M steps/s per trajectory for GillesPy2-C++/StochKit2 (not measured by them) Code: github.com/CTMCDL/codeExactDL (public, one commit 2026-05-14, **no licence**; Jupyter notebooks, TensorFlow 2.20, float32 state and time). The steps/s benchmark (Performance/Performance.ipynb) runs a fixed number of steps per trajectory from one initial state, no end time, and counts N × steps. |
| 2026 | JumpProcesses.jl PR #499, "Add a GPU kernel for SSAStepper" (release 9.31.0) [FT] | https://github.com/SciML/JumpProcesses.jl/pull/499 | KernelAbstractions GPUs | DM, MassActionJump only, one trajectory per thread | – | No numbers | – |

**GPU spatial.**
- Vigelius, Lane, Meyer, Bioinformatics 27(2):288 (2011),
  [10.1093/bioinformatics/btq622](https://doi.org/10.1093/bioinformatics/btq622): GPU Gillespie
  multiparticle method, about 35–175× vs serial GMP/MesoRD.
- Roberts, Stone, Luthey-Schulten, **Lattice Microbes**, J. Comput. Chem. 34:245 (2013),
  [10.1002/jcc.23130](https://doi.org/10.1002/jcc.23130): GPU RDME.
- Hallock et al., multi-GPU Lattice Microbes, Parallel Comput. 40 (2014),
  [10.1016/j.parco.2014.03.009](https://doi.org/10.1016/j.parco.2014.03.009): 3.91× on 4 GPUs vs 1.
- Gladkov et al., Smoldyn on GPU (SpringSim HPC 2011): over 200× [ABS].
- Dematté, IEEE/ACM TCBB 9(3):655 (2012),
  [10.1109/TCBB.2011.106](https://doi.org/10.1109/TCBB.2011.106).

**Reviews.**
- Dematté & Prandi, Brief. Bioinform. 11(3):323 (2010),
  [10.1093/bib/bbq006](https://doi.org/10.1093/bib/bbq006).
- Nobile, Cazzaniga, Tangherloni, Besozzi, Brief. Bioinform. 18(5):870 (2017),
  [10.1093/bib/bbw058](https://doi.org/10.1093/bib/bbw058).

**Bottom line on GPUs.** For **small networks and large ensembles** the 2026 bar is **about
2 × 10⁹ exact SSA steps/s on one workstation GPU** (Vilar & Saiz). That exceeds the best FPGA
figure ever reported (>1 × 10⁹ events/s, Thomas & Amano 2013, Virtex-6 SX475T). Within-trajectory
GPU parallelism pays only above about 10³–10⁵ channels (Komarov et al.).

### 3.2 CPU software

| Tool | Reference | DOI / URL | Algorithms | Parallelism | Reported performance |
|---|---|---|---|---|---|
| StochKit2 | Sanft, Wu, Roh, Fu, Lim, Petzold, Bioinformatics 27(17):2457 (2011) | 10.1093/bioinformatics/btr401 | DM, ODM, CR, adaptive tau-leap, events | Automatic multicore across realizations | No numbers in the paper. Cited at 1.3–1.5 M steps/s per trajectory by Vilar & Saiz 2026. |
| GillesPy / GillesPy2 | Abel et al., IEEE Life Sci. Lett. 2(3) (2016), 10.1109/LLS.2017.2652448; Matthew et al., Lett. Biomath. 10(1):87–103 (2023), PMC10470263 | as listed | NumPy SSA, C++ SSA, tau, CLE, tau-hybrid | Ensemble | Single-trajectory times include about 3–4 s of C++ compile. E.g. Vilar oscillator: C++ 3.17 s vs StochKit2 0.22 s. Hardware n.r. |
| StochSS | Drawert et al., PLoS Comput. Biol. 12:e1005220 (2016), PMC5145134 | as listed | Wraps StochKit2 and PyURDME | Cloud | n.r. |
| BioSimulator.jl | Landeros et al., Comput. Methods Programs Biomed. 167:23–35 (2018) | arXiv 1811.12499 | DM, FRM, NRM, ODM, SDM, tau variants | Multithreaded | "Order of magnitude" faster than StochPy, StochKit2 (8 threads) and Gillespie.jl on small models (MacBook i7) |
| **Catalyst.jl / JumpProcesses.jl** | Loman et al., PLoS Comput. Biol. 19:e1011530 (2023) | 10.1371/journal.pcbi.1011530 ; code https://github.com/SciML/Catalyst_PLOS_COMPBIO_2023 | Direct, SortingDirect, RSSA, RSSACR (plus DirectCR, NRM, CCNRM, Coevolve in JumpProcesses: Zagatti et al., JuliaCon Proc. 2024, 10.21105/jcon.00133) | 1 core, Xeon Platinum 8260 | 1–2 orders of magnitude faster than BioNetGen, COPASI, GillesPy2 and SimBiology on the 5-model BioNetGen set. Raw numbers in §3.3. |
| RSSA-CR reference implementation | Thanh, Zunino, Priami, IEEE/ACM TCBB 14(3):657 (2017) [FT] | 10.1109/TCBB.2016.2530066 ; https://iris.unitn.it/bitstream/11572/153016/2/tcbb_rssa_cr.pdf | RSSA-CR | Java, i5-540M | BCR (1122 / 24,388): 8.5× faster than PSSA-CR and 200× faster than SSA-CR. Only **900 propensity-update rounds in 10⁷ steps**, vs 10⁷ for the others. |
| pSSAlib | Ostrenko et al., PLoS Comput. Biol. 13:e1005865 (2017), PMC5730222 | as listed | DM, PDM, SPDM, PSSA-CR, PSRD | – | Relative only |
| COPASI | Hoops et al., Bioinformatics 22(24):3067 (2006) | 10.1093/bioinformatics/btl485 | DM, NRM, tau, hybrid | Single-threaded | The usual (weak) FPGA baseline |
| BioNetGen / NFsim | Harris et al., Bioinformatics 32(21):3366 (2016), 10.1093/bioinformatics/btw469; Sneddon, Faeder, Emonet, Nat. Methods 8:177 (2011), 10.1038/nmeth.1546 | as listed | Network SSA; network-free rule-based SSA | 1 core | Network-free cost does not depend on network size |
| Many-core CPU FRM | Kouskoumvekakis, Soudris, Manolakos, HPCS 2015 | 10.1109/HPCSim.2015.7237084 | FRM | SCC 48 cores, i7 8 cores | i7-5960X 8 cores: 0.47–2.24 M events/s on 2K-reaction LCSE (from HPCS 2017) |

**Algorithmic outliers (CPU).**
- Petrack & Doty, "Exactly simulating stochastic CRNs in sub-constant time per reaction",
  arXiv:2508.04079 (2025/26), with a Rust core. They report O(ℓ/√n) time for ℓ reactions among n
  molecules, under assumptions.
- Solan & Getz, "An exact tau-leaping method", arXiv:2509.12631 (2025). Exact batching of
  multiple reactions per step.

Both are new and unbenchmarked against Catalyst. They matter because they shift the CPU bar for
large-copy-number models.

### 3.3 Modern single-core CPU reference numbers (Catalyst benchmark set)

I extracted these numbers from the authors' published benchmark JSONs
(`Benchmarks/Benchmarking_results/Threads_1/*.json` in the Catalyst_PLOS_COMPBIO_2023 repository).
- Each value is the median wall time in seconds for **one trajectory** to reach simulated time T,
  on one core of a Xeon Platinum 8260.
- Units, checked in the repository's scripts: the `medians` field is in **milliseconds** in
  both files. `catalyst_make_benchmark.jl` writes `median(times)/1e6` with times in ns;
  `bionetgen_make_benchmarks.py` writes `1000 × median` with times in s. The per-run `benchmarks`
  samples in the BioNetGen files are in seconds. All values below are converted to seconds.
- Event counts are **not** stored, so events/s cannot be derived. A new design should run the same
  models to the same T and report both wall time and event count.

| Model (species / reactions) | T | Direct | SortingDirect | RSSA | RSSACR | BioNetGen SSA |
|---|---|---|---|---|---|---|
| multistate (9 / 18) | 10⁵ | 12.5 s | 10.7 s | **8.88 s** | 13.4 s | 36 s |
| multisite2 (66 / 288) | 10³ | 30.7 s | 9.58 s | **7.55 s** | – | 42.3 s |
| egfr_net (356 / 3,749) | 10³ | – (572 s at T = 100) | 108 s | 55.8 s | **26.6 s** | 453 s |
| BCR (1,122 / 24,388) | 15,995.6 | – | 10,300 s | 6,240 s | **428 s** | 40,100 s |
| fceri_gamma2 (3,744 / 58,276) | 10³ | – (196 s at T = 100) | 50.4 s | 690 s | **5.12 s** | 541 s |

The right exact algorithm changes with network size: RSSA for small and medium networks, RSSACR
for large ones. On the large models this is worth one to two orders of magnitude. An FPGA design
that implements only DM/FRM/NRM would be compared against these.

---

## 4. Algorithmic advances relevant to hardware

Notation: M = reactions, N = species, D = dependency out-degree.

| Method | Reference | DOI / URL | Cost per event | Hardware implications |
|---|---|---|---|---|
| Direct method (DM) | Gillespie, J. Phys. Chem. 81:2340 (1977) | https://www.cl.cam.ac.uk/teaching/2324/Bioinfo/papers/DanielGillespie1.pdf | O(M) search and sum | Streaming scan; for small M a parallel prefix-sum + comparator tree gives 1 event per clock per lane |
| First reaction (FRM) | Gillespie 1976/77 | – | O(M) RNG + min | Embarrassingly parallel per channel, but needs M uniforms + logs per event (Hazapis/Yoshimi). RNG-bound. |
| Next reaction (NRM) | Gibson & Bruck, J. Phys. Chem. A 104:1876 (2000) | https://resolver.caltech.edu/CaltechPARADISE:1999.ETR031 | O(D log M) | Heap is serialized pointer chasing. The FPGA answer is a comparator tree (DSD 2015), which costs BRAM/LUT that double per doubling of M. |
| Optimized direct (ODM) | Cao, Li, Petzold, J. Chem. Phys. 121:4059 (2004) | 10.1063/1.1778376 | O(M) worst case, short average | Static reorder after a pre-run; streams well. Basis of GPU-ODM. |
| Sorting direct (SDM) | McCollum et al., Comput. Biol. Chem. 30:39 (2006) | 10.1016/j.compbiolchem.2005.10.007 | O(M) worst case, adaptive | Local swap per event; cheap |
| Logarithmic direct (LDM) | Li & Petzold, UCSB tech. report (2006) | https://cse.cs.ucsb.edu/sites/default/files/publications/ldm0513.pdf | O(log M) search | Fixed-depth binary search. The prefix rewrite is O(M), so a sum tree (O(D log M) update) is the hardware form. |
| Composition–rejection (SSA-CR) | Slepoy, Thompson, Plimpton, J. Chem. Phys. 128:205101 (2008) | 10.1063/1.2919546 | O(1) expected (independent of M) | Variable-latency rejection loop. Group membership changes on updates, which is awkward for static pipelines. |
| Partial-propensity (PDM, SPDM) | Ramaswamy, González-Segredo, Sbalzarini, J. Chem. Phys. 130:244104 (2009) | 10.1063/1.3154624 | ≤ O(N) | Elementary reactions only; pointer-heavy (Komarov: "extremely difficult to parallelize") |
| PSSA-CR | Ramaswamy & Sbalzarini, J. Chem. Phys. 132:044102 (2010) | 10.1063/1.3297948 | O(1) for weakly coupled networks | As above |
| Partial propensity with delays | Ramaswamy & Sbalzarini, J. Chem. Phys. 134:014106 (2011) | https://ui.adsabs.harvard.edu/abs/2011JChPh.134a4106R | – | – |
| LOLCAT (reaction factoring, bipartite update graphs) | Indurkhya & Beal, PLoS ONE 5:e8125 (2010) | 10.1371/journal.pone.0008125 | Exploits skewed reaction/species usage | Suggests caching "hot" reactions on chip |
| Mauch & Stalzer formulations | IEEE/ACM TCBB 8(1):27 (2011) | 10.1109/TCBB.2009.47 | Comparative | Simple DM wins for small M |
| Hierarchical exact accelerated SSA | Orendorff & Mjolsness, J. Chem. Phys. 137:214104 (2012) | 10.1063/1.4766353 | Hierarchical | – |
| Constant-complexity optimal binning | Sanft & Othmer, J. Chem. Phys. 143:074108 (2015) | 10.1063/1.4928635 | O(1) for weakly coupled networks | Time-binned event tables; friendly to banked memory |
| **RSSA** | Thanh, Priami, Zunino, J. Chem. Phys. 141:134116 (2014) | 10.1063/1.4896985 | Propensity bounds over species fluctuation intervals (±10%); accept/reject on the exact propensity | **Updates only when a species leaves its interval**, which cuts update traffic by orders of magnitude. Variable-latency rejection. Delay version in the same paper. |
| RSSA for large networks, SRSSA | Thanh, Zunino, Priami, J. Chem. Phys. 142:244106 (2015) | 10.1063/1.4922923 | – | SRSSA shares one bound structure across many trajectories, so memory stays constant with ensemble size. This is **very attractive for an ensemble FPGA**. |
| tRSSA (time-dependent rates) | Thanh & Priami, J. Chem. Phys. 143:054104 (2015) | 10.1063/1.4927916 | – | – |
| **RSSA-CR** | Thanh, Zunino, Priami, IEEE/ACM TCBB 14(3):657 (2017) | 10.1109/TCBB.2016.2530066 | O(1) expected | Fastest published exact CPU method on BCR/fceri. About 65% acceptance. Firing time is Erlang-distributed over the rejections. |
| Bounded-acceptance RSSA | Thanh, Priami, Zunino, J. Chem. Phys. 144:224108 (2016) | 10.1063/1.4953559 | Approximate | Several firings between updates |
| HRSSA (hybrid) | Marchetti, Priami, Thanh, J. Comput. Phys. 317 (2016) | https://www.osti.gov/biblio/22572337 | – | RSSA for slow channels, ODE for fast ones |
| Book and review | Marchetti, Priami, Thanh, *Simulation Algorithms for Computational Systems Biology*, Springer (2017), 10.1007/978-3-319-63113-4; Simoni et al., WIREs Syst. Biol. Med. 11:e1459 (2019), 10.1002/wsbm.1459 | as listed | – | Pseudocode reference for all variants |
| Delay SSA | Barrio, Burrage, Leier, Tian, PLoS Comput. Biol. 2:e117 (2006), 10.1371/journal.pcbi.0020117; Cai, J. Chem. Phys. 126:124108 (2007), 10.1063/1.2710253 | as listed | Plus a delay queue | Needs a time-ordered pending-completion queue per trajectory (a small heap in BRAM) |
| Modified NRM (MNRM) | Anderson, J. Chem. Phys. 127:214107 (2007) | 10.1063/1.2799998 ; arXiv 0708.0370 | O(log M) | Per-channel internal times. Handles time-dependent rates and delays. Regular, local state; the natural basis for coupling in MLMC. |
| Tau-leap and step selection | Gillespie, J. Chem. Phys. 115:1716 (2001), 10.1063/1.1378322; Cao, Gillespie, Petzold, J. Chem. Phys. 123:054104 (2005), 10.1063/1.1992473 and 124:044109 (2006) | as listed | Per leap: M Poisson draws plus an O(N) τ bound | Parallel across channels, but needs **hardware Poisson/binomial samplers**. No FPGA implementation found. |
| Binomial leap / R-leap / K-leap / partitioned leap | Tian & Burrage, J. Chem. Phys. 121:10356 (2004), 10.1063/1.1810475; Chatterjee et al. 122:024112 (2005), 10.1063/1.1833357; Auger et al. 125:084103 (2006); Cai & Xu 126:074102 (2007); Harris & Clancy 125:144107 (2006), 10.1063/1.2354085 | as listed | – | Bounded samplers avoid negative populations |
| S-leaping | Lipková et al., arXiv:1802.00296 (2018) | https://arxiv.org/abs/1802.00296 | – | – |
| Slow-scale SSA, Haseltine–Rawlings hybrid | Cao, Gillespie, Petzold, J. Chem. Phys. 122:014116 (2005), 10.1063/1.1824902; Haseltine & Rawlings, J. Chem. Phys. 117:6959 (2002), 10.1063/1.1505860 | as listed | – | – |
| **Multilevel Monte Carlo** | Anderson & Higham, SIAM MMS 10(1):146–179 (2012), 10.1137/110840546; Lester, Baker, Giles, Yates, Bull. Math. Biol. 78:1640 (2016), 10.1007/s11538-016-0178-9; Lester thesis arXiv:1710.10860 (2017) | as listed | Coupled coarse/fine tau-leap paths via split Poisson processes; unbiased | Many short, regular, coupled paths make a good ensemble-FPGA workload. It turns an approximate leaping engine plus an exact correction into an unbiased estimator. |
| Spatial (NSM / RDME) | Elf & Ehrenberg, IEE Proc. Syst. Biol. 1:230 (2004), 10.1049/sb:20045021; MesoRD, Bioinformatics 21:2923 (2005), 10.1093/bioinformatics/bti431; URDME, BMC Syst. Biol. 6:76 (2012), 10.1186/1752-0509-6-76; PSRD, J. Chem. Phys. 135:244103 (2011), 10.1063/1.3666988; Isaacson, SIAM J. Appl. Math. (2009), 10.1137/070705039 | as listed | NSM: O(log K) over K subvolumes | Lattice locality suits FPGA tiling. Isaacson shows the RDME breaks down for bimolecular reactions as the voxel size shrinks. No FPGA RDME found. |
| Exact batching (2025) | Petrack & Doty, arXiv:2508.04079; Solan & Getz, arXiv:2509.12631 | as listed | Sub-constant per reaction (large n) | New; hardware suitability unexplored |

**Approximation methods beyond this table** (CLE, LNA and system-size expansion, moment closures,
FSP and tensor-train CME solvers, stochastic QSSA, PDMP and jump-diffusion hybrids, network-free
simulation, learned surrogates) are surveyed, with measurements on the benchmark networks, in
[study/approximation_methods.md](../study/approximation_methods.md) (December 2026).

**Hardware-suitability analyses in the literature.** These are thin:
- DSD 2015: DM is O(m); FRM has the same order but is easier to parallelise; NRM is the hardest
  because of its shared global structure.
- Komarov & D'Souza 2012: PSSA-CR updates are pointer-heavy. They state FPGA work was limited
  to fewer than 10⁴ reactions.
- Mickael & Mestivier, arXiv:1404.0027 (2014): a GPU acceptance–rejection selection with a
  deterministic step count.
- Thomas & Amano 2013: trade extra operations for full pipelining.

Nobody has analysed RSSA/RSSA-CR or SRSSA for FPGA. I consider that the most promising open
combination. For SRSSA this is a strong inference, not a published result.

---

## 5. Analog / mixed-signal stochastic and cytomorphic hardware since 2009 (context)

| Year | Reference | DOI / URL | Note |
|---|---|---|---|
| 2009 | Mandal & Sarpeshkar, "Log-domain circuit models of chemical reactions", ISCAS 2009 | 10.1109/ISCAS.2009.5118358 | Baseline for the line (pre-dates this survey window); US Patent 8,285,523 (2012) |
| 2009 | Mandal & Sarpeshkar, "Circuit models of stochastic genetic networks", BioCAS 2009, pp. 109–112 | 10.1109/BIOCAS.2009.5372073 | Stochastic gene activation, transcription and translation in log-domain circuits; 0.18 µm prototype |
| 2009 | Mandal, *Collective Analog Bioelectronic Computation*, MIT PhD thesis | https://dspace.mit.edu/handle/1721.1/52801 | Poisson statistics of molecules mapped onto transistor shot noise; all reactions in parallel, so run time does not grow with model size; ≥ 100× a desktop on small networks (10³–10⁶× projected) |
| 2010 | Sarpeshkar, *Ultra Low Power Bioelectronics*, CUP, cytomorphic chapter | https://www.cambridge.org/core/books/ultra-low-power-bioelectronics/cytomorphic-electronics-cellinspired-electronics-for-systems-and-synthetic-biology/0E66AA2BE5A8EB31ECFF5EFEF98C3D30 | – |
| 2011 | Daniel, Woo, Turicchia, Sarpeshkar, "Analog transistor models of bacterial genetic circuits", BioCAS 2011 | https://core.ac.uk/download/357297666.pdf | Fitted to PBAD/PlacO data |
| 2014 | Sarpeshkar, "Analog synthetic biology", Phil. Trans. R. Soc. A | 10.1098/rsta.2013.0110 | Perspective |
| 2014 | Marr & Hasler, "Compiling probabilistic, bio-inspired circuits on a field programmable analog array", Front. Neurosci. 8:86 | 10.3389/fnins.2014.00086 | Thermal-noise Bernoulli trials into exponential waiting times; Gillespie on an FPAA; >127× claimed |
| 2015 | Woo, Kim, Sarpeshkar, "A cytomorphic chip for quantitative modeling of fundamental bio-molecular circuits", IEEE TBioCAS 9(4):527 | 10.1109/TBCAS.2015.2446431 | Citation seen in reference lists only |
| 2015 | Teo, Woo, Sarpeshkar, "Synthetic biology: a unifying view and review using analog circuits", IEEE TBioCAS 9(4):453 | 10.1109/TBCAS.2015.2461446 | – |
| 2016 | Woo, MIT PhD thesis (cytomorphic chips + FPGA) | https://dspace.mit.edu/handle/1721.1/107292 | Gene and protein chips joined through FPGAs; up to 1,400 reactions; 700× vs COPASI, 30,000× vs MATLAB; amplified thermal noise |
| 2018 | Woo, Kim, Sarpeshkar, "A digitally programmable cytomorphic chip for simulation of arbitrary biochemical reaction networks", IEEE TBioCAS 12(2):360 | 10.1109/TBCAS.2017.2781253 ; PMC5922985 | Full text read: 0.35 µm BiCMOS, 4.3 × 4.0 mm, ~30 mW; 20 blocks A+B⇌C+D (≤ 60 reactions); programmed in 70 µs via a Spartan-6; mismatch σ 1 % (bipolar) to 3.6 % (MOS); correlation with software 0.627–0.999; oscillation-period error 1.7–17.6 %; not claimed exact SSA |
| 2018 | Kim, Woo, Sarpeshkar, "Fast and precise emulation of stochastic biochemical reaction networks with amplified thermal noise in silicon chips", IEEE TBioCAS 12(2):379 | 10.1109/TBCAS.2017.2786306 | Amplified thermal noise as the stochastic source; 80 reactions; 311× vs COPASI and 15,500× vs MATLAB Gillespie (abstract). The papers attribute speed-ups inconsistently: cite each figure to its own paper |
| 2020 | Medley, Teo, Woo, Hellerstein, Sarpeshkar, Sauro, "A compiler for biological networks on silicon chips", PLoS Comput. Biol. 16:e1008063 | 10.1371/journal.pcbi.1008063 | SBML-to-chip compiler. Cites up to 30,000× vs MATLAB and 700× vs COPASI. Analog matching limits precision to about 10 bits. |
| 2020 | Teo & Sarpeshkar, "The merging of biological and electronic circuits", iScience 23:101688 | PMC7607449 | Review |
| 2020 | Abo Hanna et al., "Cytomorphic electronics with memristors for modeling fundamental genetic circuits", IEEE TBioCAS 14(3) | https://cris.iucc.ac.il/en/publications/cytomorphic-electronics-with-memristors-for-modeling-fundamental- | Memristive variant [META] |
| 2021 | Beahm, Deng, Riley, Sarpeshkar, "Cytomorphic electronic systems: a review and perspective", IEEE Nanotechnology Mag. 15(6):41–53 | 10.1109/MNANO.2021.3113192 ; PMC8887891 | Emulation time constant with network size; simplified COVID-19 model on one chip; whole-cell ~10⁶× projected only |
| 2023 | Zhao, Sarpeshkar, Mandal, "A compact and power-efficient noise generator for stochastic simulations", IEEE TCAS-I 70(1):3–16 (MWSCAS 2021 version) | 10.1109/TCSI.2022.3199561 ; PMC11329235 | Amplified BJT noise with a mean-tracking filter, 0.032 mm², ~400 µA, 2 nA–2 µA; explicitly a Gaussian (moment-closure) noise model: variance and autocorrelation, not Poisson higher moments or discrete jumps; needs calibration (−31 % to +40 % across corners); board-level measurement only |
| 2026 | Green, Beahm, Cressman, Denbeaux, Tavakolian, Sarpeshkar, "Simulation of reaction-diffusion equations with reaction-reaction analog circuits", Biophys. J. 125(3):832–855 | 10.1016/j.bpj.2025.12.030 ; PMC13351851 | Reaction–diffusion on the 20-block chip (BMP-SOX9-WNT, 4 units); deterministic (noise generator off); qualitative agreement |
| 2025 | Fatime & Waqas, AIMS Bioengineering | 10.3934/bioeng.2025020 | Frames FPGAs as a digital cytomorphic substrate (ODE) |

**Relevance.** The cytomorphic line competes on speed and energy per trajectory, not on exactness.
Medley 2020 states that about 10-bit analog matching limits precision, which is the opening for an
exact digital SSA. The line continues (Zhao 2023 noise generator; Beahm 2021 review; Green 2026
reaction–diffusion), but none of its noise circuits samples the CME. The 2015–2018 chips switch one
current per block at random, and the 2023 generator is Gaussian by construction. The result is
Langevin-like, with one noise source per block in place of one per reaction: right when each noisy
reaction is balanced by its reverse, wrong when there is a net flow through the network. The
[research note](research_notes/cytomorphic_noise/README.md) has the analysis, including published
waveforms that show the error. Checked 2026-12-18 (DOIs via Crossref/PubMed; full
text read for Woo 2018, Medley 2020, Zhao 2023, Beahm 2021, Green 2026, and on 2026-12-26 for Woo 2016
and Kim 2018; the others abstract only).

### 5.1 Quantitative comparison with this project (2026-12-18)

The analog papers report speed as a multiple of COPASI (and of MATLAB Gillespie code); none reports events
per second or energy per trajectory. So COPASI's direct method was timed here on our models
([study/copasi_speed.py](../study/copasi_speed.py), basico, one process, the same SBML written by
compiler/sbml_export.py; results in study/results/copasi_speed.json). COPASI runs about 10⁷ events/s on one core
(Vilar oscillator: 144,603 events per trajectory at T = 50 in 14.4 ms).

| | Cytomorphic chips (reported) | This project (measured) |
|---|---|---|
| What is sampled | Langevin-like dynamics: amplified thermal noise, Gaussian by design (Zhao 2023), mean-tracking variance; not CME samples | Exact CME samples (direct method / RSSA); approximate engines (tau-leap, hybrid, splitting) carry a measured bias check |
| Precision | About 10 bits (Medley 2020); mismatch σ 1 % (bipolar) to 3.6 % (MOS); correlation with software 0.627–0.999, oscillation-period error 1.7–17.6 % (Woo 2018) | 24-bit propensity mantissas, 32-bit uniforms, 17-bit counts; board bit-exact against its C copy; ensembles agree with exact references to two-sample z rms ≈ 1 |
| Network size | 20 blocks, ≤ 60 reactions per chip (Woo 2018); up to 1,400 reactions over several chips and FPGAs (Woo 2016) | Board lanes ≤ 32 reactions × 16 species; CPU/GPU engines any size (egfr_net 3,749 reactions, BCR 24,388) |
| Speed vs COPASI | 311× for an 80-reaction network (Kim 2018); 700× (Woo 2016, Medley 2020). One emulated trajectory per chip, in real time scaled by the circuit time constant | Vilar (16 reactions), per trajectory of an ensemble on one device against COPASI on one core: CPU 20 threads 20×, GPU 49×, board 98× (5 × 32×16 W5 image, 9.8 × 10⁸ events/s) to 199× (10-lane pre-W5 image, 1.99 × 10⁹ events/s). Three other models: CPU 13–27×, GPU 52–75× |
| Scaling with network size | Wall clock independent of the number of reactions (all run at once) | Time per event grows slowly with M (RSSA), events per trajectory grow with the network |
| Power, energy | About 30 mW per chip (Woo 2018) | Board PL rails 4.6 nJ/event (about 0.67 mJ per Vilar trajectory), about 8–9 nJ/event whole board; GPU 51 nJ/event |
| Space | Reaction–diffusion on 4 units, deterministic (noise off) (Green 2026) | Lattice RDME in the model IR: exact, or operator splitting on CPU and GPU (4³ voxels at 10⁵ molecules: 0.74 ms per trajectory on the GPU); board lane modelled |
| Replay, calibration | Runs cannot be replayed; noise calibration −31 % to +40 % across corners (Zhao 2023) | Seeded and reproducible; no calibration |

Reading the speed row: both sides use COPASI as the baseline, but the analog figures are per emulated
trajectory and grow with network size, while ours are ensemble throughput and roughly constant per event. At
the 16-reaction size measured here the board is within 1.6–3.2× of the 311× figure, with exact statistics;
an 80-reaction network does not fit one board lane today (W7). Board figures for Vilar are the measured event
rates divided into the events per trajectory, not a separate per-trajectory run.

---

## 6. Standard benchmark models

| Model | Species / reactions | Source and DOI | Used by |
|---|---|---|---|
| Decaying-dimerizing | 3 / 4. c = (1, 0.002, 0.5, 0.04), X₁(0) = 10⁵ | Gillespie, J. Chem. Phys. 115:1716 (2001), 10.1063/1.1378322 | Li & Petzold GPU; Sumiyoshi; tau-leap papers |
| Schlögl (bistable) | 1 dynamic species (+ 2 buffered) / 4. k = (3e-7, 1e-4, 1e-3, 3.5), A = 1e5, B = 2e5. Parameter sets vary between papers. | Vellela & Qian, J. R. Soc. Interface 6:925 (2009), PMC2838355 | cuTauLeaping; the classic bistability test of RNG and tail accuracy |
| Michaelis–Menten | 4 / 3 | – | cuTauLeaping; GillesPy2; BioSimulator.jl |
| Reversible isomerization | 3 / 3 | Kang 2025, 10.3390/math13203305 | GPU edge benchmark |
| Lotka; Brusselator; Oregonator | 2–3 / 3–5 | Gillespie 1977 | Yoshimi 2004 (Lotka); Klingbeil TPDS (Oregonator) |
| LacZ/LacY gene expression | 23 / 22 (secondary count); Salwiński used an 11-reaction / 12-species reduction | Kierzek, Bioinformatics 18:470 (2002), 10.1093/bioinformatics/18.3.470 | Salwiński 2004; S-leaping |
| p53–Mdm2 | 3 / 6 | Zhou et al. 2011 | cuda-sim |
| Vilar circadian oscillator | 9 / 16 | Vilar, Kueh, Barkai, Leibler, PNAS 99:5988 (2002), 10.1073/pnas.092133899 (confirmed: Vilar & Saiz's Performance notebook uses this model's 16 reactions and rate constants) | GPU bar of 1.9 × 10⁹ steps/s; GillesPy2 |
| Toggle switch | 2 genes | Gardner, Cantor, Collins, Nature 403:339 (2000), 10.1038/35002131; BIOMD0000000507 | Common bistable test |
| MAPK cascade | Counts vary by variant (not verified) | Kholodenko, Eur. J. Biochem. 267:1583 (2000), 10.1046/j.1432-1327.2000.01197.x; BIOMD0000000010 | RSSA papers; MLMC papers |
| ASYN (α-synuclein) | 90 / 136 (DSD 2015, checked) | Ouzounoglou et al., BMC Syst. Biol. 8:54 (2014); BIOMD0000000559 | **Only real model in the Manolakos FPGA papers** |
| Linear chain (LCS / LCSE) | N / M = N (scalable). The Manolakos LCS(E) variant is 2nd/3rd order, m = 512–4096. | Thanh et al. TCBB 2017; DSD 2015 | Scalability benchmarks |
| Colloidal aggregation | N / ⌊N²/2⌋ | Ramaswamy et al. 2009; Thanh 2017 | Komarov GPU-ODM; RSSA-CR; pSSAlib |
| **multistate** | 9 / 18 | Stefan et al., PLoS Comput. Biol. 2014, 10.1371/journal.pcbi.1003844. (Gupta & Mendes 2018 list a 6 / 8 "multi-state" variant; don't mix them.) | Catalyst / JumpProcesses |
| **multisite2** | 66 / 288 | Colvin et al., Bioinformatics 25:910 (2009), 10.1093/bioinformatics/btp066 | Catalyst |
| **egfr_net** | 356 / 3,749 | Blinov et al., Biosystems 83:136 (2006), 10.1016/j.biosystems.2005.06.014 | Catalyst; SciMLBenchmarks EGFR page |
| **BCR** | 1,122 / 24,388; about 546 propensities affected per firing | Barua, Hlavacek, Lipniacki, J. Immunol. 189:646 (2012), 10.4049/jimmunol.1102003 | Catalyst; RSSA-CR |
| **fceri_gamma2** | 3,744 / 58,276 | Faeder et al., J. Immunol. 170:3769 (2003), 10.4049/jimmunol.170.7.3769 | Catalyst. (A different FcεRI variant, 354 / 3,680, appears in Donovan et al., J. Chem. Phys. 139:115105 (2013).) |

Cross-check source for the BioNetGen set: Gupta & Mendes, Computation 6:9 (2018),
[10.3390/computation6010009](https://doi.org/10.3390/computation6010009), PMC6013266.

**Recommendation.** Report on at least the following:
- Dimerization–decay, Schlögl and the Vilar oscillator, for comparability with the GPU and FPGA
  literature.
- multistate, multisite2, egfr_net, BCR and fceri_gamma2 to the same T as Catalyst (§3.3), for
  comparability with the modern CPU state of the art.
- ASYN, for direct comparison with the only modern FPGA numbers.

---

## 7. Synthesis: what this implies for a ZC706 design

### 7.1 What is solved

- Exact SSA maps to FPGAs; this has been demonstrated since 2004.
- Ensemble pipelining can reach about 10⁹ events/s for small models (Thomas & Amano 2013).
- Runtime-loadable parametric cores exist (Manolakos group), at about 2 M events/s per core.
- Hardware uniform RNGs with BigCrush/PractRand-clean multistream behaviour exist and are cheap:
  ThundeRiNG, xoroshiro-aox, Philox.
- Accurate pipelined −ln U units are standard: ICDF/segmented polynomial with ulp bounds.
- On the algorithm side, the CPU state of the art moved decisively to rejection-based methods
  (RSSA, RSSA-CR) for medium and large networks. Ensemble GPU DM reached about 2 × 10⁹ steps/s
  on small models.

### 7.2 What is open (each is a publishable gap)

1. Any FPGA implementation after 2017, and in particular on a Zynq SoC with ARM-side model
   loading and analysis.
2. Any FPGA implementation of **RSSA / RSSA-CR / SRSSA**, composition–rejection,
   partial-propensity, delay SSA, MNRM, tau-leaping (Poisson/binomial samplers), MLMC, or spatial
   NSM/RDME. None was found.
3. A **fair** comparison: against multicore Catalyst/JumpProcesses (RSSA/RSSACR) and a modern
   GPU (Vilar & Saiz 2026; JumpProcesses GPU kernel), reported in events/s and joules per event.
4. A quantitative study of **RNG quality, uniform resolution and fixed-point propensity error** on
   SSA statistics. No paper found; DiSH only asserts the problem.
5. Large networks (BCR, fceri_gamma2) on FPGA at all. Prior FPGA work stops at m ≤ 4096
   (16K in ICECS 2012), with a BRAM-bound dependency graph.

### 7.3 Candidate design points for the XC7Z045

These are my inferences from the cited numbers and need resource estimation before commitment.

**A. Ensemble-parallel exact DM (or RSSA) for small networks, M ≲ 64–256.**
- Pattern after Thomas & Amano: interleave many trajectories through a fully pipelined
  propensity-update → sum-tree → selection → state-update datapath, with one event per clock per
  lane.
- At 200 MHz, every 5 lanes give 1 G events/s, provided the propensity multipliers fit the
  900 DSPs. That is enough to match the 2026 GPU bar only if about 10 lanes fit (my arithmetic).
- Per-trajectory state (N counts, M propensities, a₀, t, RNG key) lives in LUTRAM or BRAM. At
  M = 64 and 32-bit words, 19.2 Mb of BRAM holds thousands of in-flight trajectories.
- **Differentiators against GPUs:** energy per event, and deterministic latency. Raw throughput is
  probably not one (the ZC706 board power is roughly an order below a workstation GPU, but I found
  no published energy-per-event numbers to quote).

**B. Exact RSSA / RSSA-CR (or SRSSA) for large networks, M = 10³–6 × 10⁴.**
- Keep propensity bounds, groups and species intervals on chip. Put the reaction→species and
  species→reaction graphs in PL DDR3.
- RSSA's key property: bounds are recomputed only when a species leaves its fluctuation interval
  (900 update rounds in 10⁷ BCR steps). That turns the dependency-graph traffic which defeated
  DSD 2015 into rare DDR bursts.
- Rough sizing, my arithmetic: BCR's dependency graph *expanded* reaction-to-reaction is about
  24,388 × 546 ≈ 1.3 × 10⁷ edges, or about 200 Mb at 15 bits per edge. (546 is the average
  number of propensity updates per firing, per the RSSA-CR paper; checked.)
  - *Correction (2026-12-14, design_space.md §4):* that is the size of the expanded form only.
    Stored factored, as reaction → changed species plus species → reactions that use it (at most
    2M edges for elementary reactions), the same information is about 2 Mb and fits on chip.
  - The real obstacle for DM/NRM on BCR is the **work**: about 546 propensity updates per event.
    RSSA removes it.
- The rejection loop gives variable latency. Use several independent trajectories per engine to
  hide it, as SRSSA shares bound structures across trajectories.
- The target to beat is Catalyst RSSACR on one Xeon core: BCR to T = 15,996 in 428 s;
  fceri_gamma2 to T = 1000 in 5.1 s. Multicore Catalyst scales that by the core count.

**C. MLMC / tau-leap ensemble engine (optional, approximate plus correction).**
- Anderson–Higham coupling is regular and ensemble-parallel.
- It needs pipelined Poisson/binomial samplers. These are unpublished on FPGA: a novelty and a
  risk.

### 7.4 Pitfalls reported, or implied by the numbers

- **RNG.**
  - Do not use plain LFSRs (Salwiński's design, the Cornell correlation) or raw MT19937/WELL
    without awareness of their linear-complexity failures.
  - Give every trajectory an independent stream: Philox key = trajectory ID, or xoshiro jump, or
    ThundeRiNG-style.
  - Test streams interleaved with BigCrush and PractRand.
  - Use ≥ 48-bit uniforms with U = 0 excluded, and test the −ln U tail explicitly (Thomas CSUR
    2007 method).
- **Fixed-point propensities.**
  - Propensities span many decades. The selection comparison r₂·a₀ needs at least as many bits as
    the ratio a_max/a_min you intend to honour.
  - Cumulative a₀ maintained incrementally drifts. Recompute it periodically, or use an exact
    integer sum tree: integer mantissas with a shared exponent per block.

  No published FPGA error analysis exists. The Manolakos designs side-stepped the issue with
  float32, at about 97 cycles per event.
- **Time accumulation.** With float32, t + τ stops advancing once t/τ ≳ 2²⁴ (my arithmetic). Long
  runs of 10⁹ events need 64-bit fixed or double time. None of the FPGA papers discusses this.
- **Dependency-graph memory.** DSD 2015's BRAM bound: 16 cores at m = 256, 2 cores at m = 4096.
  The fix is algorithmic (RSSA), not architectural.
- **Load imbalance across trajectories.** Event counts per trajectory to a fixed T vary widely,
  especially in bistable models. Ensemble schedulers need dynamic trajectory refill rather than
  lockstep batches. GPU papers report CPU wins below about 100–1024 simulations
  (cuTauLeaping; PySB GPU_SSA).
- **Within-trajectory parallel scaling.** The FRM SoC loses efficiency beyond 16 PEs because of the
  O(log C) min tree (StochSoCs 2017). The ReCSiP NRM network was limited by interconnect Fmax.
- **Host I/O of trajectory data (my arithmetic).**
  - At 10⁹ events/s, an 8-byte event record (time + reaction ID) is 8 GB/s. That is about 6× the
    10GbE line rate (about 1.25 GB/s) and close to the measured 11 GB/s PL DDR3.
  - Output must be reduced on chip: state sampled at fixed output times (the usual SSA output),
    running moments and histograms per output time, or first-passage times. Raw event logs should
    be limited to debug.
  - DSD 2015 and StochSoCs used Ethernet/NoC but report no I/O analysis.
- **Baselines.** Report against:
  - Catalyst/JumpProcesses (RSSA/RSSACR), single- and multi-thread, on the §3.3 models and T;
  - StochKit2 multicore;
  - a GPU ensemble DM (Vilar & Saiz or the JumpProcesses GPU kernel).

  Single-thread COPASI speedups, the norm in the FPGA literature, will not be credible in 2027.

---

## 8. Notes on correctness of the record (errata found while surveying)

- Salwiński & Eisenberg, not "Salwinski & Eskin".
- arXiv 1710.10860 is C. Lester's Oxford thesis on MLMC. It is not a Thanh survey.
- The Marchetti/Priami/Thanh book is *Simulation Algorithms for Computational Systems Biology*
  (Springer 2017).
- BioSimulator.jl is in Comput. Methods Programs Biomed. (2018), not Bioinformatics.
- Dematté & Prandi 2010 is a Brief. Bioinform. review, not an IET Syst. Biol. GPU-SSA paper.
- "GPU-ODM" is Komarov & D'Souza 2012.
- The DSD 2015 "3290 MCycles/s" and StochSoCs "MR/s" figures are clock-cycle and
  propensity-evaluation rates. The true event rates are about 30 M/s and 13–25 M/s.

## 9. Unverified or partially verified (do not cite numbers from these without checking)

- **Keane et al. 2004 and Macchiarulo 2008.** Only abstracts were read. Whether the algorithms are
  exact or time-stepped, the devices, and the RNGs are unknown.
- **Yoshimi et al. 2004–2008.** Only abstracts. The figures below are from search snippets and
  were not verified:
  - number formats, RNGs and devices beyond those in the abstracts;
  - the "up to 1023 reactions" figure;
  - the IPSJ Japanese paper's "16-thread NRM 4.2× vs Q6600 (RTL simulation)";
  - the master's-thesis FRM "about 60× vs Xeon 2.8 GHz".
  - Yoshimi PhD thesis PDF: https://comp.lab.uec.ac.jp/wp-content/uploads/2013/08/yoshimi_phd_pub.pdf (connection refused).
- **Thomas & Amano 2013.** Full text read 2026-12-17 (local copy, not redistributed). It gives
  no device-level utilisation and no power.
- **Hazapis & Manolakos 2011 / ICECS 2012.** Abstracts only; absolute event rates were not read.
- **Thurmon 2005 / Vanguri 2010 theses.** Abstracts only; Vanguri's speedup is not reported in the
  abstract.
- **PySB GPU_SSA (Pino et al. 2020).** Hardware, models and speedups were not reached (bioRxiv rate
  limit).
- **Lattice Microbes 2013, Gladkov 2011 Smoldyn-GPU.** Full texts were not read.
- **SciMLBenchmarks Jumps pages.** Timings are plot-only.
- **Catalyst S1 Table A.** Not read. §3.3 numbers come from the repository JSONs instead, and the
  BioNetGen units are inferred to be seconds.
- **Woo, Kim, Sarpeshkar TBioCAS 2015.** Citation from reference lists; the IEEE page was not
  opened.
- **"Beahm et al." cytomorphic stochastic-noise chip.** Not found.
- **"Cytomorphic Electronic Systems: a review and perspective", IEEE Nanotechnology Magazine
  (2021).** Authors unconfirmed.
- **MAPK (Kholodenko 2000) species/reaction counts, and Thanh's "large MAPK".** Not verified.
- **LacZ/LacY 23 / 22 counts.** Secondary source only.
- **Isaacson SIAM J. Appl. Math. 70(1):77–111.** Volume and pages not confirmed.
- **K-leap and implicit-tau DOIs.** Not retrieved. The Cai 2007 delay-SSA DOI is from a secondary
  listing.
- **Delayed-RSSA, IJBRA 2019, 10.1504/IJBRA.2019.099573.** Author list not seen.
- **Thomas & Luk LUT-SR / JVLSI numbers.** Not read in full. Chandrasekaran & Amira MT figures are
  from a snippet only. No Philox or PCG FPGA paper with resource counts was found. CORDIC-log RNG
  papers were not found.
- **FPGA whole-cell translation (TASEP) simulator, PubMed 34813269 (2021).** Seen only in a search
  snippet; not an SSA design.
- **Li & Petzold GPU "2005" mention.** Search snippet only. The confirmed paper is IJHPCA 2010.
