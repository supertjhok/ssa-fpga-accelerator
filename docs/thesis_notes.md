# Thesis notes: stochastic chemical kinetics, read for a hardware SSA

**Source:** S. Mandal, PhD thesis, MIT EECS, 2009 (`mandal_phd_eecs_2009.pdf`, local copy).
Page numbers below are PDF pages. The relevant parts are:

| Section | Pages | Content |
|---|---|---|
| §5.15 Stochasticity in Chemical Reactions | 354–364 | CME, CLE, Fokker–Planck, moment closure, exact SSAs, tau-leaping, spatial (RDME/NSM) |
| §5.16–5.17 | 364–370 | Noise in biology (intrinsic/extrinsic, neural), log-normal distributions |
| Ch. 6 Circuit Models of Chemical Reactions | 371–448 | Translinear analog chip for mass-action kinetics; §6.2.9 noise in chemistry vs electronics (400–403) |
| Ch. 7 Circuit Models of Genetic Networks | 449–502 | Gene-expression chip; §7.1.4 noise model (458–463); App. B LFSRs (498–502) |
| §8.2.2 Future Work | 509–511 | Co-processor system, on-board analysis, hardware RNG |

The theory section is a compact survey written in 2008–09. Its algorithm table (Table 5.2, p. 361)
stops at 2007, and the only accelerator work it cites is Salwinski & Eisenberg 2004 (FPGA), Li &
Petzold 2008 preprint (GPU) and Marr et al. 2008 (analog RNG). Everything after that is in
[literature_survey.md](literature_survey.md).

## 1. The model a hardware SSA has to implement (pp. 354–356)

- Well-stirred volume `V`, constant temperature; `N` species, `M` reactions.
- State `x ∈ ℕ^N` (molecule counts). Stoichiometry matrix `S` (M×N, small integers); row `s_j` is
  the state change of one firing of reaction `j`.
- Propensity `a_j(x) = c_j · h_j(x)`:

  | reaction order | `c_j` | `h_j(x)` |
  |---|---|---|
  | 0: `∅ → …` | `k_j · V` (rate per volume × volume) | 1 |
  | 1: `A → …` | `k_j` | `x_A` |
  | 2: `A + B → …` | `k_j / V` | `x_A · x_B` |
  | 2: `A + A → …` | `2 k_j / V` | `x_A (x_A − 1) / 2` |

  (The thesis gives the 1st- and 2nd-order rows; the 0th-order row is the standard completion.)
  For hardware this means a propensity unit needs, per reaction, at most one multiply of two
  counts (or `x(x−1)`), one multiply by a constant, and a halving. Higher-order and non-mass-action
  (Hill, Michaelis–Menten) rate laws break this regularity; Ch. 7 uses Hill functions for gene
  activation (p. 460), so a programmable design should decide early whether to support them.
- Markov assumption: each elementary reaction is memoryless. Composite reactions with delays are
  not (p. 356) — that is the delay-SSA case, relevant for transcription/translation (Table 6.2:
  delays of minutes to tens of minutes).

## 2. The equations, from exact to approximate (pp. 356–359)

1. **Chemical master equation** (5.160): exact, and intractable except for tiny systems — the
   reason SSAs exist.
2. **Chemical Langevin equation** (5.161): valid when there is a "macroscopically infinitesimal"
   `dt` in which (a) no propensity changes noticeably and (b) every reaction fires many times
   (`a_j dt ≫ 1`). Relative noise scales as `1/√a_j`.
3. **Fokker–Planck** (5.163–5.164): the PDE form of the CLE; a truncated Kramers–Moyal expansion.
4. **Moment hierarchy**: not closed in general. Mass-fluctuation kinetics (Gomez-Uribe & Verghese
   2007) closes it by setting third moments to zero and gives means and covariances at ODE cost.
5. Thermodynamic limit → deterministic mass-action ODEs, *except* for multistable systems, whose
   long-time behaviour the ODEs get wrong. Those are exactly the cases where SSA ensembles are needed.

## 3. Simulation algorithms (pp. 359–363)

- An SSA produces one sample trajectory; distributions need many runs (Monte Carlo). **This is the
  main source of parallelism for an accelerator: independent trajectories.**
- "Exact" = each trajectory has exactly the CME's probability. Every exact SSA answers two
  questions per event: *which* reaction fires next and *when*.
- **First reaction method** (Gillespie 1976): one exponential variate per reaction per step,
  take the minimum. `M` random numbers per event.
- **Direct method** (Gillespie 1977): two uniforms per event — `τ = −ln(u₁)/a₀` and the reaction
  `μ` chosen by `Σ_{j<μ} a_j < u₂ a₀ ≤ Σ_{j≤μ} a_j`, with `a₀ = Σ a_j`.
- Later exact variants listed (Table 5.2): next reaction (Gibson & Bruck 2000: dependency graph +
  indexed priority queue, reuses random numbers), optimized/modified direct (Cao et al. 2004),
  sorting direct (McCollum et al. 2006), just-in-time (Lok & Brent 2005), event leaping (Riedel &
  Bruck 2005). All mathematically equivalent; all slow when counts are large because every event
  is simulated.
- **Tau-leaping** (Gillespie 2001), eqs. 5.165–5.167: fire `K_j ~ Poisson(a_j(x) τ)` of each
  reaction over a leap `τ` chosen so that no propensity changes much (the *leap condition*, "a
  small-signal approximation"). When every `a_j τ ≫ 1`, Poisson → Gaussian and tau-leaping becomes
  an Euler step of the CLE. Choosing `τ` is the hard part; variants: implicit (stiff), trapezoidal,
  binomial (avoids negative counts), optimized/adaptive τ selection, slow-scale SSA.
- **Stiffness**: exact SSAs spend all their time on the fast subsystem. Table 6.2 (p. 372) shows how
  wide the spread is in cells: protein state changes in 1–100 µs, binding in ms–s, mRNA lifetimes in
  minutes to hours, cell generations in hours to days, i.e. **10⁸–10¹⁰ between fastest and slowest**.
  A hardware SSA that only speeds up exact event-by-event simulation hits this wall too.
- **StochSim** (molecule-based, fixed `Δt`) is a first-order approximation of SSA; slower for most networks.
- **Spatial**: the reaction–diffusion master equation on sub-volumes sized near the reactive mean
  free path; the next-subvolume method (NSM) combines the direct method (which reaction, in a
  sub-volume) with the next-reaction method (which sub-volume). Spatial SSA is a 3D-grid problem,
  the closest structural match to the existing FDFD streaming hardware.

## 4. Points from the thesis that bear on hardware design

- **Cost model has changed.** The thesis quotes (p. 373, from Marr et al. 2008) that generating the
  exponential random number takes about 98 % of a software SSA's time, and Gibson & Bruck's
  observation that one RNG call cost 10 divisions (p. 360). On an FPGA a uniform RNG is a few hundred
  LUTs producing a word per clock, and `−ln(u)` is a pipelined table + polynomial. The costs that
  remain are the **propensity update** (data-dependent on which reaction fired) and **reaction
  selection** (a search over `M` partial sums). Designs should be judged on those.
- **Network shape.** Intracellular networks have about **2–3 reactions per species** (p. 509; the
  analog chip had 5, and ran short of state variables). This sizes the propensity and
  dependency-graph memories relative to the species store.
- **Exactness of correlations.** The analog chips reproduced power spectral densities of
  fluctuations but could not reproduce exact correlated fluctuations from conservation laws
  (pp. 400–403). An exact digital SSA does this by construction, which is a real argument for the
  FPGA route over the analog one.
- **I/O bottleneck.** The co-processor envisaged in Future Work (pp. 510–511) puts a
  microcontroller beside the simulator to run many trajectories, keep results on board and do
  simple analyses so raw trajectories need not cross the link. On the ZC706 the dual Cortex-A9 plus
  1 GiB PS DDR3 fill that role directly, over the AXI path already built for the FDFD solver.
- **Random numbers.** App. B describes maximal-length LFSRs (used on the gene chip for noise).
  A single LFSR is a poor source of *uniform words* for SSA: successive outputs are linearly related
  and fail standard statistical tests. A hardware SSA needs a generator chosen and tested for that
  purpose (survey §2).

## 5. Analytic test cases a hardware SSA can be checked against

The working rule carried over from the FDFD project is "bit-exact to a software model first, then
statistically correct against theory". These systems have closed-form answers:

| System | Reactions | Exact result | Source |
|---|---|---|---|
| Birth–death | `∅ →(k) X`, `X →(γ) ∅` | Stationary `X ~ Poisson(k/γ)`: Fano factor 1 | standard |
| Two-stage gene expression | `∅ →(k_r) mRNA`, `mRNA →(γ_r) ∅`, `mRNA →(k_p) mRNA + P`, `P →(γ_p) ∅` | `⟨mRNA⟩ = k_r/γ_r`, mRNA Poisson; `⟨P⟩ = (k_p/γ_p)⟨mRNA⟩`; protein Fano `1 + k_p/(γ_r + γ_p)` | thesis eqs. 7.16–7.19 give the two limits `1 + k_p/γ_r` (`γ_p ≪ γ_r`) and `1 + k_p/γ_p` (`γ_p ≫ γ_r`); the general form is Thattai & van Oudenaarden 2001 |
| Telegraph promoter | `B* ⇌ A` (`k_a`, `γ_a`) | On-fraction `D = k_a/(k_a + γ_a)` (eq. 7.15); Lorentzian PSD with `τ = 1/(k_a + γ_a)` | p. 460 |
| Reversible isomerisation | `A ⇌ B`, `A + B = n` | Binomial stationary distribution; `ΔA = −ΔB` exactly | p. 401 |
| Isomerisation chain | `A₁ ⇌ … ⇌ A_{N+2}` | Correlation of `A₁` and `A_{N+2}` goes from −1 at `N = 0` toward 0, independent of mean count | Fig. 6-4, p. 402 (simulated) |
| Dimerisation | `A + A → B`, `B → C` | Exercises `x(x−1)/2`; compare with CME by direct numerical solution at small `n` | Fig. 6-26 (measured on the analog chip) |

The first four test the "which" and "when" steps, the propensity combinatorics and conservation;
together they are a cheap correctness suite before any benchmark model is run.
