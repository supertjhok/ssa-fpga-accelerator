# Spatial dependence: from compartments to full diffusion

Study note, 2026-12-16. This is part of the large-network and approximation study ([README.md](README.md),
[approximation_methods.md](approximation_methods.md)). The question is how to add spatial structure to the accelerator
efficiently. The progression runs from a few well-mixed compartments, through a lattice of voxels (the reaction-diffusion
master equation, RDME), to continuous diffusion of individual particles.

Code:
- [spatial.py](spatial.py): turns any network into a compartment/voxel network.
- [hybrid.c](hybrid.c): also simulates growing and dividing volumes (§3.2).
- [spatial_os.c](spatial_os.c): operator-splitting RDME simulator.
- [spatial_bench.py](spatial_bench.py): the measurements. Results are in `results/spatial_bench.json`.

## 1. The one fact that organises everything

**A compartment model and a lattice RDME are both ordinary chemical master equations.** Each species is copied into every
compartment (A becomes A@1, A@2, …). Each reaction is copied into the compartments where it occurs. Its stochastic constant
is rescaled by volume:
- zero order: c/V;
- first order: c;
- bimolecular: c·V.

Transport, or diffusion, of species s from compartment v to a neighbour w is one more first-order reaction, A@v → A@w,
with rate k = D/h² on a lattice of spacing h (Gillespie, Hellander & Petzold 2013; Isaacson & Peskin 2006 for general
meshes).

So the following run on spatial models unchanged: the lane, its compiler, netstat (exact RSSA), the hybrid, tau-leaping and
MFK. [spatial.py](spatial.py) makes this transformation; its `compartmentalize()` output is an ordinary network. This is
the *only* ingredient a multi-compartment model needs. What changes with resolution is size and event mix:

| Quantity | Grows as |
|---|---|
| species | N·V |
| reaction channels | M·V + (hop channels ≈ 2·d·V per diffusing species) |
| events | reactions + **hops**; hops dominate once h is small, since a molecule hops at 2d·D/h² |

Particle-based "full diffusion" (Smoluchowski dynamics) is the one rung that is *not* a CME. It tracks each molecule's
position. Its lattice limit is the RDME, with the caveat in §3.

## 2. What each rung costs: measurements

Test case: reversible binding A + B ⇌ C in a 1 µm cube.
- Rates: c_on chosen so 38% is bound; c_off = 1/s.
- Diffusion: D = 1 µm²/s for A and B, 0.5 for C, so a hop rate of D/h² to each face neighbour.
- Two copy levels: 10³ and 10⁵ molecules each of A and B.
- Scripts: [spatial_bench.py](spatial_bench.py), with results in `results/spatial_bench.json` and `.log`.

**A. Multi-compartment is free.**
- Gene expression split into nucleus and cytoplasm: transcription in the nucleus, one-way mRNA export, translation and
  decay in the cytoplasm.
- That is 5 reactions × 4 species, so it fits a Design A lane.
- Exact RSSA against MFK (exact for this linear network), 20,000 trajectories: |z| ≤ 1.3, variance ratios 0.985–1.004.
- Transport is 9.6% of events.

**B. A lattice is a much bigger network, dominated by hops** (exact RSSA, δ = 0.1, WMIN = 0):

| Copies | Voxels | Reactions × species | Events / trajectory (T = 1 s) | Hop share | RSSA acceptance | Bound updates / event | Count bits | Net share (W = 100) |
|---|---|---|---|---|---|---|---|---|
| 10³ | 1 | 2 × 3 | 829 | 0 | 0.80 | 0.049 | 10 | 49% |
| | 2³ | 88 × 24 | 2.05 × 10⁴ | 96.0% | 0.90 | 0.12 | 7 | 32% |
| | 4³ | 992 × 192 | 1.19 × 10⁵ | 99.3% | 0.89 | 2.8 | 5 | 40% |
| | 8³ | 9,088 × 1,536 | 5.52 × 10⁵ | 99.85% | 0.72 | 7.0 | 4 | 47% |
| 10⁵ | 1 | 2 × 3 | 8.27 × 10⁴ | 0 | 0.79 | 0.0011 | 17 | 42% |
| | 2³ | 88 × 24 | 2.05 × 10⁶ | 96.0% | 0.87 | 0.0010 | 14 | **4.7%** |
| | 4³ | 992 × 192 | 1.19 × 10⁷ | 99.3% | 0.90 | 0.0017 | 11 | **4.5%** |
| | 8³ | 9,088 × 1,536 | 5.52 × 10⁷ | 99.85% | 0.91 | 0.070 | 8 | **5.6%** |

- **Cost.** Going from one volume to 8³ voxels multiplies the events by 670 at a fixed molecule count; all of the
  increase is diffusion.
- **RSSA behaves very well at high copy numbers.** A hop almost never moves a voxel-species out of its interval: 0.002
  bound updates per event up to 4³.
- **RSSA degrades as voxels empty.** At about one molecule per voxel (10³ at 8³), it needs 7 bound updates per event at
  acceptance 0.72.
- **Count width shrinks** from 17 bits for one volume to 4–8 bits on the lattice.
- **Hops are reversible pairs.** At high copy numbers 95% of them cancel within T/100, which is a reduction opportunity.
  At 10–40 per voxel, 32–47% are net.
- None of the lattices fits a Design A lane (32 × 16).

**C. Methods on the 4³ lattice.** Accuracy is against the exact ensemble, over voxel-species with mean > 1. Wall time is
per trajectory, on 20 threads.

| Copies per voxel-species | Method | Work per trajectory | ms / trajectory | Mean z max | Verdict |
|---|---|---|---|---|---|
| ~8 (10³) | exact RSSA | 1.19 × 10⁵ events | 1.24 | – | reference |
| | hybrid (θ 30 or 100) | nothing is fast | 1.22 | 3.2 | = exact |
| | tau-leap ε 0.03 | 27,800 steps | **68.8** | 3.1 | 55× slower: low counts make most channels critical |
| | operator splitting, k·dt 0.2 | 1.1 × 10⁵ draws | 0.25 | 2.9 | 5× faster |
| | operator splitting, k·dt 0.05 | 3.1 × 10⁵ draws | 0.84 | 2.9 | 1.5× faster |
| ~840 (10⁵) | exact RSSA | 1.19 × 10⁷ events | 103 | – | reference |
| | hybrid CLE θ 100 | 576 fast channels, 1.04 × 10⁶ steps | **2,103** | 2.8 | 20× slower: every slow event forces a global step over all hops |
| | hybrid CLE θ 1000 | – | – | – | stopped after 14 min: about 970 A per voxel sits at θ, so the fast set flickers |
| | tau-leap ε 0.03 | 1,066 steps | 7.2 | 2.4 | 14× faster |
| | operator splitting, k·dt 0.05 | 5.5 × 10⁵ draws | 5.8 | 2.6 | **18× faster** |
| | operator splitting, k·dt 0.01 | 2.7 × 10⁶ draws | 12.8 | 2.9 | 8× faster |

**D. Operator splitting needs k·dt ≤ 0.05 near gradients.**
- Case: 8 voxels in a line, with a source in voxel 0 and decay everywhere, against MFK (exact).
- k·dt = 1 gives z up to 34, 0.5 up to 12, 0.2 up to 4.8; 0.05 and 0.01 are within 2σ.
- On the uniform lattice in C, even 0.2 is accurate, because the uniform state is stationary under the split operator.
- That holds only with a **per-link** hop probability q = 1 − e^(−k·dt), the same both ways on every link. The first
  version split 1 − e^(−m·k·dt) evenly over the m neighbours. That breaks detailed balance at boundary voxels: z = 9.5
  at 10⁵ copies even at k·dt 0.05.

**Cost rule for splitting.**
- Per occupied voxel-species, a step costs about 2·m̄ binomial draws (two half-steps, leave plus split).
- Exact simulation costs m̄·k·n̄ hops per unit time.
- With dt = κ/k, draws/hops ≈ 2/(κ·n̄), where n̄ is the mean molecules per voxel-species. At κ = 0.05: 40/n̄.
- Measured: 12 with a source (n̄ ≈ 1.5), 2.7 at 10³ (n̄ ≈ 8, empty splits skipped), 0.047 at 10⁵ (prediction 0.047).
- **Splitting wins once voxels hold more than about 40 molecules per species**, and it needs no global event order.


## 3. The ladder, with the literature

### 3.1 Multi-compartment (a handful of well-mixed volumes)

Examples: nucleus/cytoplasm, membrane/cytosol, organelles, cells in a tissue. Compartments have their own volumes and
reaction sets, joined by transport reactions, which are often one-way (export, secretion). SBML has compartments natively.
BioNetGen's cBNGL adds compartment topology to rule-based models (Harris et al. 2009, not re-checked).

The accelerator needs nothing new.
- The compiler sees a network C times larger, so a Design A lane (32 reactions × 16 species) holds a 2–4 compartment model
  of a small network.
- Larger models are the "large network" problem already studied: Design B wide lanes, SRSSA and the hybrid.
- The SBML importer ([compiler/sbml_import.py](../compiler/sbml_import.py)) already converts models with several
  fixed-size compartments.
- Volumes enter only through the rescaled constants. `compartmentalize(scale_volume=False)` takes per-compartment constants
  as given.

### 3.2 Compartments whose volume changes slowly (growth, division)

A cell that grows changes every concentration at a fixed molecule count. With a volume V(t), a reaction of molecular
order n has propensity a(x)·V(t)^(1−n):
- zero-order production grows with V;
- first-order reactions are unchanged;
- bimolecular reactions are diluted as 1/V.

At division, every species is partitioned binomially, and one daughter is followed (a lineage) or both (a population).
Several shortcuts are common, and the exact treatments are cheap.

- **The usual shortcut, "effective dilution"**, replaces growth and division by a first-order decay at the growth rate.
  - It gets means right. It misses the noise that binomial partitioning adds, and the cell-cycle variation of the rates.
  - Beentjes, Perez-Carrasco & Grima 2020 (Phys. Rev. E 101:032403, [arXiv:1912.04337](https://arxiv.org/abs/1912.04337))
    give exact solutions with bursting, a cell cycle, replication and binomial partitioning. The effective-dilution
    (negative binomial) result is a good approximation only when few mRNAs are made per cycle.
  - Lu, Volfson, Tsimring & Hasty 2004 ([preprint](https://synbio.ucsd.edu/pages/labs/lev_stuff/papers/Lu_etal.pdf))
    rederive the Gillespie algorithm for a growing volume. They show it matters when reactions are as slow as growth.
- **Exact simulation with time-dependent rates.**
  - Integrating the cumulative hazard works: Anderson's modified next-reaction method, 2007 (not re-checked).
  - So does thinning against a bound, as in the Extrande method (Voliotis et al. 2016, PLoS Comput. Biol., not
    re-checked).
  - Thinning is what RSSA already does. **tRSSA** (Thanh & Priami 2015, J. Chem. Phys. 143:054104,
    [reprint](https://iris.unitn.it/bitstream/11572/113066/1/tRSSA_reprint.pdf)) folds the time range of each rate into
    the propensity bounds, and the trajectory stays exact.
- **What we built**, in [hybrid.c](hybrid.c) (exact and hybrid modes):
  - V(t) = e^(g(t−t_birth)), with optional division at V = 2 by an exact Binomial(n, ½) (popcounts of random bits).
  - Bounds are rebuilt per *window* in which V changes by at most 1%. a_lo and a_hi take the min/max volume factor over
    the window, and acceptance uses V at the candidate's time. This is the tRSSA construction, so it is exact.
  - Validation and cost are in [hybrid.md](hybrid.md#volume-growth-and-division):
    - Poisson birth–death with growth matches theory to |z| ≤ 1.5;
    - dimerisation with growth and division matches an independent reference to |z| ≤ 1.8;
    - +10% wall time on BCR.
- **On the lane:**
  - Every reaction of the same order in the same compartment shares one factor V^(1−n). So the hardware needs a
    **per-(compartment, order) scale register**, not per-reaction constants.
  - Keep a separate partial propensity sum per class: zero-order, first-order, and bimolecular per compartment. The total
    is then Σ_k f_k,max·S_k. A window refresh rewrites a handful of scale registers in O(1), instead of the O(M) bound
    rebuild the prototype does.
  - Acceptance needs one extra multiply by f(t_candidate)/f_max: a table or linear interpolation of e^(gt) over the
    window, fed by the ARM.
  - The SBML importer currently flags a varying compartment as "slow path"
    ([compiler/sbml_import.py](../compiler/sbml_import.py)). This construction keeps it on the lane.
  - Division is an ARM job between lane runs: halve the slot's counts binomially, reset t_birth. It is the same break
    point the lane already has for time-triggered SBML events.
- **Multi-compartment growth** (a nucleus and a cytoplasm growing at different rates) is the same construction with one
  V_k(t) per compartment. Transport between compartments of different volume is first-order in the source count, so it
  needs no scaling.

### 3.3 Lattice RDME, exact

- **Next-subvolume method (NSM):** Elf & Ehrenberg 2004; MesoRD, Hattne, Fange & Elf 2005; URDME, Drawert, Engblom &
  Hellander 2012. Each voxel runs the direct method, and a priority queue over voxels picks the next voxel to fire. Work is
  O(log V) per event.
- **The cost is the hops.** Diffusion events are the vast majority, and their rate grows as h⁻² (1/h² per molecule), so as
  V^(2/3) for a fixed number of molecules in 3-D. The spatial leaping papers state this explicitly (Iyengar, Harris & Clancy
  2010, "spatial partitioned leaping", [arXiv:1003.2845](https://arxiv.org/abs/1003.2845)). This is measured in §2.
- **RSSA fits this structure well.** A hop changes two species by ±1. With fluctuation intervals, an abundant voxel-species
  rarely leaves its interval, so most hops cost a candidate draw, an accept and two increments, with no propensity update.
  The measured bound updates per event are in §2.
- **Exact parallelism is the hard part.** Voxels interact only with neighbours, but the exact process has zero lookahead.
  Parallel exact NSM therefore needs optimistic (Time-Warp) or conservative discrete-event simulation across subdomains,
  with rollbacks or null messages (Dematté & Mazza 2008; Jeschke et al. 2008; both not re-checked). Every
  high-performance spatial code we found gives up exactness at this point.

### 3.4 Lattice RDME, approximate: operator splitting, leaping and hybrids

- **Operator splitting / multiparticle diffusion (MPD-RDME).**
  - Alternate a diffusion step (all molecules of a voxel move together: binomial/multinomial splits) with a reaction step
    (independent SSA per voxel for Δt). This is Lattice Microbes (Roberts, Stone & Luthey-Schulten 2013, J. Comput. Chem.;
    multi-GPU: Hallock et al. 2014, [PMC4039640](https://pmc.ncbi.nlm.nih.gov/articles/PMC4039640)).
  - STEPS TetOpSplit uses the same splitting on tetrahedral meshes (Hepburn, Chen & De Schutter 2016,
    [arXiv:1512.03126](https://arxiv.org/abs/1512.03126)). The parallel version reports more than 3,600× over serial SSA on
    2,000 processes in the best case and 500× with calcium influx on 1,000 (Chen & De Schutter 2017, Front.
    Neuroinform. 11:13, [PMC5301017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5301017)).
  - Splitting removes the global event order: every voxel advances Δt independently, so the method is embarrassingly
    parallel. Its error is O(k·Δt) per step.
  - Diffusive finite-state projection (DFSP; Drawert, Lawson, Petzold et al. 2010) is the splitting variant with an exact
    local diffusion operator.
- **Spatial tau-leaping.** Binomial tau-leap over hops and reactions (Marquez-Lago & Burrage 2007, J. Chem. Phys., not
  re-checked); partitioned leaping in space (Iyengar et al. 2010). These pay only where the per-voxel copy numbers are large.
- **Spatial hybrids.**
  - Abundant species diffuse as a PDE (or CLE) on the same mesh, while rare ones keep exact hops. Examples: the adaptive
    hybrid RDME (Ferm, Hellander & Lötstedt 2010, not re-checked) and the general hybrid literature in
    [approximation_methods.md](approximation_methods.md) §1.
  - The tension is that the hybrid wants many copies per voxel, and resolution divides copies by V.
- **Fast-diffusion lumping.**
  - When the diffusion time across the domain (L²/D) is short compared with the reaction times (small Damköhler number),
    the domain is effectively well mixed. One compartment is then exact in the limit.
  - This is the multiscale version of QSSA: resolve space only where it matters.

### 3.5 The RDME's own limit, and full diffusion

- **The RDME does not converge as h → 0 with bimolecular reactions.** In 3-D the chance that two molecules meet in the same
  voxel vanishes as voxels shrink (Isaacson 2009; [arXiv:1211.6772](https://arxiv.org/abs/1211.6772)). Below a critical h,
  no choice of mesoscopic rate reproduces Smoluchowski binding times (Hellander, Hellander & Petzold 2012, Phys. Rev. E
  85:042901; 2015, [arXiv:1411.0611](https://arxiv.org/abs/1411.0611)). So the standard RDME has a *finest useful
  resolution*, a few times the reaction radius.
- **Two lattice fixes stay CMEs.**
  - The convergent RDME (CRDME; Isaacson 2013, [arXiv:1211.6772](https://arxiv.org/abs/1211.6772)) lets molecules in
    *neighbouring* voxels react.
  - The generalized RDME of Hellander & Petzold 2016 (Phys. Rev. E 93:013307,
    [arXiv:1503.07279](https://arxiv.org/abs/1503.07279)) does the same.
  - Cross-voxel reactions are just more reaction channels (A@v + B@w → C@v). Both are still lane-compatible networks,
    with more channels per voxel.
- **Particle-based (Smoluchowski) simulation**, with each molecule a point that diffuses continuously:
  - Smoldyn (Andrews & Bray 2004), MCell and ReaDDy use fixed time-step Brownian dynamics with reaction radii.
  - GFRD/eGFRD (van Zon & ten Wolde 2005; Takahashi, Tănase-Nicola & ten Wolde 2010) are exact event-driven methods using
    Green's functions of single- and two-particle domains.
  - Spatiocyte (Arjunan & Tomita 2010; parallel pSpatiocyte,
    [PMC6990473](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6990473/)) is a lattice-particle method.
  - Cost scales with molecules × steps, not with species. This is particle-engine hardware (closer to molecular-dynamics
    machines) and a different design from a reaction lane.
  - **Coupling** keeps particles only where needed (near a membrane or a binding site) and compartments elsewhere: the
    two-regime method (Flegg, Chapman & Erban 2012, J. R. Soc. Interface,
    [PMC3306650](https://pmc.ncbi.nlm.nih.gov/articles/PMC3306650); 2-D analysis
    [arXiv:1304.5487](https://arxiv.org/abs/1304.5487)).

### 3.6 Prior hardware

| Work | What it is | Status of its numbers |
|---|---|---|
| GridCell | Particle-based 3-D simulator: random walks on a voxel grid with crowding (Boulianne, Al Assaad, Dumontier & Gross, BMC Syst. Biol. 2:66, 2008, [PMC2517591](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC2517591/)). Boulianne's 2010 McGill master's thesis gives a pipelined VLSI/FPGA architecture "between one and two orders of magnitude" faster | A "76× on one Virtex-6" figure appears in a search snippet; we could not open the thesis to confirm it (the old eScholarship URL now redirects) |
| GPU spatial SSA | Vigelius et al. 2011, Bioinformatics 27(2):288 | – |
| Lattice Microbes MPD-RDME | Single and multi-GPU | – |
| Parallel STEPS | MPI | – |
| FPGA lattice RDME, exact or operator-split | None found, in agreement with the earlier survey ([docs/literature_survey.md](../docs/literature_survey.md)) | – |

## 4. Mapping to the accelerator

Four mappings, in order of cost. Each is measured above or below.

1. **Multi-compartment (C compartments, small C): already supported.**
   - It is a C-times-larger network: transport is first-order, and volumes enter the constants.
   - The SBML importer already converts fixed-size compartments; volumes enter each law's conversion.
   - [spatial.py](spatial.py) `compartmentalize(..., scale_volume=False, moves=[...])` builds them from any network.
   - Design A holds C·N ≤ 16 species and C·M + transports ≤ 32 reactions. Beyond that is the large-network path (Design
     B, the hybrid).
   - **Growing compartments** need the per-(compartment, order) scale registers of §3.2, and division as an ARM
     break point.
2. **Lattice, operator-split: "voxels as slots", the natural FPGA design. It is unclaimed: no FPGA RDME has been
   published.**
   - Under splitting, every voxel runs the *same* small reaction network independently for dt. That is what a Design A
     lane already does with its 64 slots, which hold 64 trajectories of one network.
   - Map slot = voxel: a lane is a 4³ block of voxels, or 64 voxels × 1 trajectory.
   - Between reaction phases, a **diffusion stage** sweeps the voxel × species array:
     - one binomial for the leavers and m−1 for the split per voxel-species;
     - an exchange with the 6 neighbours;
     - an exchange of boundary faces between lanes for larger lattices.
   - This is a stencil with line buffers, which FPGAs do well, plus a binomial sampler unit. That unit is the new
     hardware: exact inversion below a mean of about 40, a normal or BTPE approximation above.
   - Changes to the lane:
     - a per-step horizon (each slot stops at the step boundary rather than at T);
     - slot state loaded and stored from the diffusion stage;
     - counts of 8–17 bits per voxel suffice (measured above).
   - Load per reaction phase: at k·dt = 0.05 and 4³ voxels, about 0.04 reaction events per voxel per step at 10³ copies
     and about 4 at 10⁵.
     - At 10³ copies the lane is idle most of a step: the diffusion stage dominates, and the case is cheap anyway.
     - At 10⁵ copies the phases balance.
   - Splitting pays at more than about 40 molecules per voxel-species (§2). Below that, exact is cheaper per trajectory
     and the lattice is small.
3. **Lattice, exact (NSM/RSSA): an ensemble engine.**
   - The lattice is one large CME, of about 1,000 channels at 4³. It fits a Design B wide lane, with ensembles across
     slots as now.
   - RSSA is well suited at high copy numbers: 0.002 bound updates per hop. With SRSSA, the shared intervals would hold
     too.
   - A single large lattice is serial at one event per clock per lane. Exact parallel NSM needs optimistic or
     conservative PDES across tiles, with rollbacks. Not recommended: splitting's error is controllable, and §2 D shows
     it.
   - This engine is the accuracy reference for small lattices.
4. **Spatial hybrid (abundant species diffuse as a PDE, rare species hop): not as built.**
   - Our global-step hybrid is 20× *slower* than exact on the lattice: every slow event forces a step of all 576 hop
     channels.
   - A spatial hybrid has to be local: per-voxel continuous state advanced with operator splitting (diffusion as a
     linear stencil, which the stage in item 2 can run as a deterministic update or a CLE update). Slow reactions stay
     exact per voxel.
   - That is item 2 with a cheaper diffusion operator for abundant species, the Ferm–Hellander–Lötstedt direction. It is
     the right next prototype only if item 2's binomial cost dominates at very high copy numbers.
5. **Full diffusion (particles): out of scope for the lane.**
   - Smoldyn, eGFRD and similar cost per molecule per step, and need positions, neighbour searches and Green's functions:
     a molecular-dynamics-style engine. GridCell is the FPGA precedent.
   - The way to approach finer resolution on the lattice is the CRDME/GRDME (§3.5). Cross-voxel reactions are ordinary
     channels, so items 2–3 run them with a larger neighbourhood per voxel.
   - Two-regime coupling (particles near a membrane or a site, voxels elsewhere) is a CPU/ARM concern on top of item 2.

**Recommendation.**
- Multi-compartment and growth now: the compiler front end plus scale registers.
- Then a software model of the voxel-slot operator-splitting lane, as stage 1 did for Design A:
  - bit-accurate counts and binomial sampler;
  - the per-step horizon;
  - the boundary exchange.
- Validate it against exact RSSA on 4³ lattices (this note's harness) and against MFK with sources, before any RTL.
- Exact lattice ensembles go on Design B.
- Particle methods are not planned.

Caveats:
- One reaction network (reversible binding) and one geometry (a cube with reflecting faces); a 4³ comparison of methods.
- The hybrid's spatial failure is for a *global* integrator. A local one was not built.
- Operator splitting's accuracy was checked on moments only, and its draw cost assumes one binomial per occupied
  voxel-species per half-step.


## 5. Lattices in the model IR (W6, 2026-12-18)

The prototype above works on plain `.net` networks. Since W6 a lattice is part of the model IR
([compiler/lattice.py](../compiler/lattice.py) `on_lattice`, `Model.on_lattice`), so the voxels keep every IR
feature: growth and division (each voxel is V/nv; hop rates scale as V^(−2/D); kept species stay in every voxel),
rational and time-dependent laws (programs read the voxel's counts and V/nv; a law that reads species but not V
is refused unless `programs="per_voxel"`), time and state events (triggers and observables read totals,
assignments apply per voxel), observables and the grid. The hops are ordinary first-order reactions, so every
exact engine runs the expanded network as it is; the splitting engines read the hops from the `ssair` text:

| Engine | Method | 4³ binding, 10³ copies | 10⁵ copies |
|---|---|---|---|
| rssa_cpu | exact RSSA on the expanded network | 1.23 ms | 75 ms |
| split_cpu | hybrid.c mode 3: Strang splitting, RSSA per voxel | 1.06 ms | 4.4 ms |
| split_cpu, old path | spatial_os.c (plain models) | 0.73 ms | 5.7 ms |
| split_gpu | ssa_ir.cu, one block per trajectory, a thread per voxel | 0.39 ms | 0.74 ms |
| board, voxel-slot lane | C model, 4 samplers, 200 MHz (projected, per lane) | 1.50 ms | 2.94 ms |

Compute time per trajectory, T = 1, k·dt = 0.05, 20 CPU threads; all agree with the exact ensemble (two-sample z
rms 0.92–0.98, variance error 1.3–3.6 %). On a 2³ lattice with growth, division, a Hill law in V, a dose event,
an observable and a state event, split_cpu and split_gpu agree with exact RSSA (z rms 0.89–1.02) and with each
other at 64,000 trajectories (0.84–0.90). Results: [w6_check.jsonl](w6_check.jsonl),
[results/voxel_lane_check.json](results/voxel_lane_check.json).

## References

Linked references above were opened in this study. Items marked "not re-checked" are cited from memory or from a search
abstract, and their volume and page details should be confirmed before publication.

- Anderson D.F. (2007) A modified next reaction method for simulating chemical systems with time dependent propensities
  and delays. J. Chem. Phys. 127:214107 (not re-checked).
- Andrews S.S., Bray D. (2004) Stochastic simulation of chemical reactions with spatial resolution and single molecule
  detail. Phys. Biol. 1:137 (not re-checked).
- Arjunan S.N.V., Tomita M. (2010) A new multicompartmental reaction-diffusion modeling method links transient membrane
  attachment of E. coli MinE to E-ring formation. Syst. Synth. Biol. 4:35 (not re-checked).
  pSpatiocyte: [PMC6990473](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6990473/).
- Beentjes C.H.L., Perez-Carrasco R., Grima R. (2020) Exact solution of stochastic gene expression models with
  bursting, cell cycle and replication dynamics. Phys. Rev. E 101:032403. [arXiv:1912.04337](https://arxiv.org/abs/1912.04337).
- Boulianne L., Al Assaad S., Dumontier M., Gross W.J. (2008) GridCell: a stochastic particle-based biological system
  simulator. BMC Syst. Biol. 2:66. [PMC2517591](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC2517591/).
- Chen W., De Schutter E. (2017) Parallel STEPS: large scale stochastic spatial reaction-diffusion simulation with high
  performance computers. Front. Neuroinform. 11:13. [PMC5301017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5301017).
- Drawert B., Engblom S., Hellander A. (2012) URDME: a modular framework for stochastic simulation of reaction-transport
  processes in complex geometries. BMC Syst. Biol. 6:76 (not re-checked).
- Drawert B., Lawson M.J., Petzold L., Khammash M. (2010) The diffusive finite state projection algorithm for efficient
  simulation of the stochastic reaction-diffusion master equation. J. Chem. Phys. 132:074101 (not re-checked).
  [PDF](https://cse.cs.ucsb.edu/sites/cse.cs.ucsb.edu/files/publications/DFSP.pdf).
- Elf J., Ehrenberg M. (2004) Spontaneous separation of bi-stable biochemical systems into spatial domains of opposite
  phases. Syst. Biol. 1:230 (next-subvolume method; not re-checked).
- Ferm L., Hellander A., Lötstedt P. (2010) An adaptive algorithm for simulation of stochastic reaction-diffusion
  processes. J. Comput. Phys. 229:343 (not re-checked).
  [Copy](https://www.academia.edu/17514700/An_adaptive_algorithm_for_simulation_of_stochastic_reaction_diffusion_processes).
- Flegg M.B., Chapman S.J., Erban R. (2012) The two-regime method for optimizing stochastic reaction-diffusion simulations.
  J. R. Soc. Interface 9:859. [PMC3306650](https://pmc.ncbi.nlm.nih.gov/articles/PMC3306650). 2-D analysis:
  [arXiv:1304.5487](https://arxiv.org/abs/1304.5487).
- Gillespie D.T., Hellander A., Petzold L.R. (2013) Perspective: stochastic algorithms for chemical kinetics. J. Chem.
  Phys. 138:170901 (not re-checked).
- Hallock M.J., Stone J.E., Roberts E., Fry C., Luthey-Schulten Z. (2014) Simulation of reaction diffusion processes over
  biologically relevant size and time scales using multi-GPU workstations. Parallel Comput. 40:86.
  [PMC4039640](https://pmc.ncbi.nlm.nih.gov/articles/PMC4039640).
- Hattne J., Fange D., Elf J. (2005) Stochastic reaction-diffusion simulation with MesoRD. Bioinformatics 21:2923 (not
  re-checked).
- Hellander S., Hellander A., Petzold L. (2012) Reaction-diffusion master equation in the microscopic limit. Phys. Rev. E
  85:042901. [Accepted version](https://link.aps.org/accepted/10.1103/PhysRevE.85.042901).
- Hellander S., Hellander A., Petzold L. (2015) Reaction rates for mesoscopic reaction-diffusion kinetics. Phys. Rev. E
  91:023312 (volume not re-checked). [arXiv:1411.0611](https://arxiv.org/abs/1411.0611).
- Hellander S., Petzold L. (2016) Reaction rates for a generalized reaction-diffusion master equation. Phys. Rev. E
  93:013307. [arXiv:1503.07279](https://arxiv.org/abs/1503.07279).
- Hepburn I., Chen W., De Schutter E. (2016) Accurate reaction-diffusion operator splitting on tetrahedral meshes for
  parallel stochastic molecular simulations. J. Chem. Phys. 145:054118 (not re-checked).
  [arXiv:1512.03126](https://arxiv.org/abs/1512.03126).
- Isaacson S.A. (2009) The reaction-diffusion master equation as an asymptotic approximation of diffusion to a small
  target. SIAM J. Appl. Math. 70:77 (not re-checked).
- Isaacson S.A. (2013) A convergent reaction-diffusion master equation. J. Chem. Phys. 139:054101 (venue not re-checked;
  an OSTI listing disagrees). [arXiv:1211.6772](https://arxiv.org/abs/1211.6772).
- Isaacson S.A., Peskin C.S. (2006) Incorporating diffusion in complex geometries into stochastic chemical kinetics
  simulations. SIAM J. Sci. Comput. 28:47 (not re-checked).
- Iyengar K.A., Harris L.A., Clancy P. (2010) Accurate implementation of leaping in space: the spatial partitioned-leaping
  algorithm. J. Chem. Phys. 132:094101 (not re-checked). [arXiv:1003.2845](https://arxiv.org/abs/1003.2845).
- Lu T., Volfson D., Tsimring L., Hasty J. (2004) Cellular growth and division in the Gillespie algorithm. Syst. Biol.
  1:121 (venue not re-checked). [Preprint](https://synbio.ucsd.edu/pages/labs/lev_stuff/papers/Lu_etal.pdf).
- Marquez-Lago T.T., Burrage K. (2007) Binomial tau-leap spatial stochastic simulation algorithm for applications in
  chemical kinetics. J. Chem. Phys. 127:104101 (not re-checked).
- Roberts E., Stone J.E., Luthey-Schulten Z. (2013) Lattice Microbes: high-performance stochastic simulation method for
  the reaction-diffusion master equation. J. Comput. Chem. 34:245 (not re-checked).
  [Project page](https://luthey-schulten.chemistry.illinois.edu/lm/).
- Thanh V.H., Priami C. (2015) Simulation of biochemical reactions with time-dependent rates by the rejection-based
  algorithm. J. Chem. Phys. 143:054104. [Reprint](https://iris.unitn.it/bitstream/11572/113066/1/tRSSA_reprint.pdf).
- Takahashi K., Tănase-Nicola S., ten Wolde P.R. (2010) Spatio-temporal correlations can drastically change the response
  of a MAPK pathway. PNAS 107:2473 (eGFRD; not re-checked).
- van Zon J.S., ten Wolde P.R. (2005) Green's-function reaction dynamics: a particle-based approach for simulating
  biochemical networks in time and space. J. Chem. Phys. 123:234910 (not re-checked).
- Voliotis M., Thomas P., Grima R., Bowsher C.G. (2016) Stochastic simulation of biomolecular networks in dynamic
  environments. PLoS Comput. Biol. 12:e1004923 (not re-checked).
- Vigelius M., Lane A., Meyer B. (2011) Accelerating reaction-diffusion simulations with general-purpose graphics
  processing units. Bioinformatics 27:288. [OUP](https://academic.oup.com/bioinformatics/article/27/2/288/284652).
