# Approximation methods beyond tau-leaping: literature, and what fits this project

Companion to [README.md](README.md), whose tau-leap results showed that leaping does more work than
exact SSA on realistic rule-based networks: 15–18 Poisson draws per exact event on egfr_net. This
note surveys the other families of approximation, measures which of the benchmark networks each
could serve ([flux_structure.py](flux_structure.py)), and says what each would mean for the
hardware.

The repository's [literature survey](../docs/literature_survey.md) §4 lists the leaping variants,
MLMC, slow-scale SSA, Haseltine–Rawlings and HRSSA in one table. The diffusion, expansion, closure,
master-equation, QSSA, PDMP/jump-diffusion, network-free and learned-surrogate families below are
new.

The best single entry point is the tutorial review by Schnoerr, Sanguinetti and Grima, J. Phys. A
50:093001 (2017), [arXiv:1608.06582](https://arxiv.org/abs/1608.06582). It covers the CLE, the
system-size expansion and LNA, moment closures, time-scale separation and hybrid methods, with a
numerical comparison.

## 1. The families

| Family | What is approximated | Valid when | Error control | Work structure | Fit to this project |
|---|---|---|---|---|---|
| **Leaping** (τ, implicit τ, binomial, R-, K-, S-leap; MLMC on top) | Firings in an interval are independent of the state changes inside it | Every propensity changes little per step | ε, step size; MLMC corrects the bias | One draw per active reaction per step | Measured: loses on rule-based networks (README §tau-leaping). Implicit τ (Rathinam et al.) only fixes stiffness, not the draw count. R/K-leaping fix the number of firings per step, but still draw per reaction. |
| **Chemical Langevin equation (CLE)** | Poisson firings → Gaussian increments; continuous counts | Every reaction fires many times per step: large copy numbers | Uncontrolled truncation of the Kramers–Moyal expansion (Grima, Thomas, Straube 2011); breaks down (negative counts, √ of negatives) at low copy (complex CLE: Schnoerr et al. 2014) | One Gaussian per reaction per step: the same count as leaping | Same draw-count problem as leaping on large networks. Useful only as the fast half of a hybrid. |
| **System-size expansion / LNA** | Gaussian fluctuations about the ODE solution, to first order in Ω^−½ | Large volume, monostable | Higher orders of the expansion | ODEs for mean and covariance: O(N²) unknowns | Done: the LNA mode of [mfk.py](mfk.py), used as MFK's self-check. |
| **Moment closure** (MFK, derivative matching, conditional closures) | Higher moments by a closure rule | Unimodal, not oscillating | None a priori; can give unphysical results (Schnoerr thesis) | ODEs, O(N²) | Done: MFK on the ARM (README). |
| **Finite state projection (FSP), tensor-train CME solvers** | Truncates the state space; exact on it, with a computable error bound | The probability mass sits in a manageable state set | Rigorous bound on the truncated mass | Sparse linear algebra on the state set; QTT (quantized tensor-train) formats reach more than 10⁸ states | Not for the benchmark networks (state spaces of 10³⁰⁰ and up). A host-side **exact distribution** for small lane models, to validate histograms beyond means and variances. |
| **Time-scale separation: slow-scale SSA (ssSSA), nested SSA, stochastic QSSA / total QSSA** | Fast reactions at (conditional) equilibrium; simulate only slow reactions with effective propensities | Fast subsystem relaxes much faster than the slow dynamics. Stochastic QSSA needs **more** than deterministic QSSA validity (Thomas, Straube, Grima 2011; Kim, Josić, Bennett 2014; Eilertsen & Schnell 2021) | Asymptotic in the time-scale ratio; total QSSA less sensitive, but challenged (Song, Lee, Kim 2025) | Removes the fast events entirely. The slow propensities become **non-mass-action** functions: rational, or the root of a quadratic for A + B ⇌ C. | The event reduction is measured below: up to 25–55× on BCR, 4–10× on fceri_gamma2 and multistate. Hardware needs a propensity unit for those functions, or an ARM-maintained table. |
| **Hybrids: Haseltine–Rawlings, Salis–Kaznessis, HRSSA, adaptive partition (Hepp et al.), PDMP (Duncan, Erban, Zygalakis), jump-diffusion (Ganguly, Altıntan, Koeppl)** | High-copy / fast reactions as ODE or CLE; the rest exact | The continuous part has large copy numbers. The partition may need to adapt as copy numbers change. | Ganguly et al. give error bounds that drive the partition | ODE/CLE integration of the fast part, plus exact SSA of slow reactions with time-varying propensities | **The best fit.** HRSSA (Marchetti, Priami, Thanh 2016) is built on RSSA: the species bounds absorb the ODE drift of the continuous species, so RSSA's thinning stays exact for the slow reactions while bounds hold. That is a Design B lane plus an ODE integrator (ARM or a small fabric unit) updating the continuous species. Measured below: 97 % of BCR events and 58 % of egfr_net's touch only species at ≥ 1,000 copies. |
| **Network-free (agent-based, rule-level) exact simulation: NFsim** | Nothing: exact, without enumerating species and reactions | – | – | Cost independent of the network's size (Sneddon, Faeder, Emonet 2011) | The CPU route for the class the lanes can't serve: huge M with low copy numbers (fceri_gamma2). |
| **Learned surrogates: DeepCME, Nessie, SDnet** | A network trained on CME solutions or SSA samples predicts distributions across parameters | Within the trained parameter range | Empirical; SDnet (2025) aims at guaranteed reliability | Training needs many simulations; inference is cheap | Not a simulation method for the lanes. A **consumer** of them: Nessie trains on stochastic simulations, so the accelerator's ensemble throughput is its training-data source. |

## 2. Measured: what the reductions and hybrids could remove

[flux_structure.py](flux_structure.py), [results/flux_structure.json](results/flux_structure.json).
netstat (exact RSSA, K = 1) groups reactions by net state change, and pairs each group with the
group of opposite change. Two measures follow:
- **Net share:** the fraction of events left after a pair's forward and reverse firings cancel. It is
  counted per trajectory and per window of T/W. This approximates the events a fast-equilibrium
  reduction (ssSSA, QSSA, nested SSA) would still simulate, so 1/net share bounds its gain.
  - Coarse windows overstate the cancellation.
  - Fine windows with few events per group understate it, through the √n imbalance of a few firings.
  - The truth lies inside the range.
- **High-copy share:** events whose touched species (reactants and changed species) were all at
  ≥ 10, 100 or 1,000 copies when they fired. This approximates what a hybrid could hand to ODE/CLE.

| Network (T) | Events / trajectory | In reverse pairs | Net share, W = 10 / 100 / 1000 | Possible reduction | Touched species all ≥ 100 / ≥ 1,000 |
|---|---:|---:|---|---:|---|
| BCR (1) | 3.1 × 10⁶ | 100 % | 1.8 % / 2.4 % / 4.3 % | **23–55×** | 100 % / **97 %** |
| fceri_gamma2 (100) | 3.3 × 10⁵ | 98 % | 10 % / 15 % / 26 % | **4–10×** | 0 % / 0 % |
| multistate (50) | 7.0 × 10⁴ | 99.7 % | 11 % / 14 % / 25 % | 4–9× | 65 % / 4 % |
| egfr_net (10) | 2.6 × 10⁶ | 99 % | 38 % / 39 % / 45 % | 2.2–2.6× | 88 % / 58 % |
| Vilar (100) | 2.8 × 10⁵ | 61 % | 63 % / 66 % / 67 % | 1.5× | 22 % / 10 % |
| multisite2 (10) | 2.6 × 10⁵ | 51 % | 98 % / 98 % / 98 % | none | 24 % / 0 % |

Reading:
- **BCR's flux is almost entirely fast reversible binding among high-copy species.** That puts it
  squarely in the domain of both hybrids (97 % of events) and fast-equilibrium reductions (23–55×
  fewer events).
  - It explains stage 0's puzzle that BCR's event rate decays after a transient: the exact
    simulators spend their time on binding/unbinding churn.
  - An HRSSA-style hybrid would simulate a few percent of the events exactly, and integrate the rest.
- **fceri_gamma2's flux is also mostly reversible churn (4–10×), but at low copy numbers.**
  - Hybrids are out: nothing is continuous.
  - A slow-scale reduction is in principle possible.
  - Its fast subsystem is coupled through shared receptors, so deriving the effective slow
    propensities is itself a research problem.
  - NFsim is the established exact alternative.
- **egfr_net gains only 2–3× from either.** Its flux has a real net direction over the window
  (signalling, not churn). SRSSA lanes at full exact rate remain the plan.
- **multistate (a lane model) has 4–9× of churn.** A slow-scale reduction would shrink a Design A
  run, but these runs already take milliseconds.
- **Vilar and multisite2 have little to remove.**

## 3. What this changes in the plan

1. **Leaping-type methods (τ, R, K, S, CLE as a whole-network method, MLMC): no hardware.** The
   per-step draw count scales with the active reactions, and on rule-based networks almost every
   draw is 0 (README).
2. **The approximation worth building toward is an HRSSA-style hybrid on the Design B lane.**
   - RSSA bounds already tolerate species that drift inside their intervals, so continuous species
     integrated elsewhere (on the ARM, or in a small ODE unit) can feed the lane without changing
     its fast path.
   - Exits, now also caused by the ODE drift, go to the slow path as before.
   - For BCR this could turn a 2-lane, 3 × 10⁸ events/s design into one that simulates 3 % of the
     events exactly: an effective 25× more.
   - Before any hardware: a software prototype on BCR and egfr_net, measuring accuracy against exact
     ensembles (means, variances, distributions of the slow species) and the exact-event reduction.
     It needs an adaptive partition (Hepp et al.; Ganguly et al.), as copy numbers move.
   - **Done (2026-12-16), [hybrid.md](hybrid.md):**
     - BCR: 1,481× fewer exact events at the noise floor of a 1,000-trajectory comparison, 40× faster on the CPU.
     - egfr_net: 2–4×, and slower than exact, as the net share predicted.
3. **Slow-scale reduction** needs non-mass-action propensities in the lane: rational functions, or
   the quadratic-root form for binding. It is worth considering only if a network class needs it
   that hybrids can't serve, i.e. low-copy churn like fceri_gamma2. That is a research question
   first.
4. **FSP on the host** as a distribution-level validator for small lane models: exact histograms,
   not just moments.
5. **Network-free simulation (NFsim) is the CPU comparison** for the fceri_gamma2 class, alongside
   RSSA-CR. Stage 0 did not include it.

Caveats:
- BCR was measured at T = 1 and fceri_gamma2 at T = 100, not the stage-0 T = 1,000.
- The net share is a bound, not a simulated reduction: whether the eliminated churn is fast
  *enough* for ssSSA to be accurate depends on time-scale ratios. Those need the prototype.

## References

Verified against the publishers' or arXiv pages during this survey, except where marked.

- Schnoerr, Sanguinetti, Grima, "Approximation and inference methods for stochastic biochemical
  kinetics — a tutorial review", J. Phys. A 50:093001 (2017), [arXiv:1608.06582](https://arxiv.org/abs/1608.06582).
- Gillespie, "The chemical Langevin equation", J. Chem. Phys. 113:297 (2000), 10.1063/1.481811
  (not re-checked).
- Grima, Thomas, Straube, "How accurate are the nonlinear chemical Fokker-Planck and chemical
  Langevin equations?", J. Chem. Phys. 135:084103 (2011), [arXiv:1106.4891](https://arxiv.org/abs/1106.4891).
- Schnoerr, Sanguinetti, Grima, "The complex chemical Langevin equation", J. Chem. Phys. (2014),
  [arXiv:1406.2502](https://arxiv.org/abs/1406.2502).
- Gómez-Uribe, Verghese, "Mass fluctuation kinetics", J. Chem. Phys. 126:024109 (2007).
- Munsky, Khammash, "The finite state projection algorithm for the solution of the chemical master
  equation", J. Chem. Phys. 124:044104 (2006) (not re-checked).
- Gupta, Mikelson, Khammash, "A finite state projection algorithm for the stationary solution of the
  CME", [arXiv:1704.07259](https://arxiv.org/abs/1704.07259) (2017).
- Kazeev, Khammash, Nip, Schwab, "Direct solution of the CME using quantized tensor trains", PLoS
  Comput. Biol. 10:e1003359 (2014), [PMC3953644](https://pmc.ncbi.nlm.nih.gov/articles/PMC3953644).
- Cao, Gillespie, Petzold, "The slow-scale stochastic simulation algorithm", J. Chem. Phys.
  122:014116 (2005), 10.1063/1.1824902.
- E, Liu, Vanden-Eijnden, "Nested stochastic simulation algorithm for chemical kinetic systems with
  disparate rates", J. Chem. Phys. 123:194107 (2005) (not re-checked). Kan, Lee, Othmer, "A
  multi-time-scale analysis of chemical reaction networks II: stochastic systems", J. Math. Biol.
  (2016), [arXiv:1508.05990](https://arxiv.org/abs/1508.05990).
- Thomas, Straube, Grima, "Limitations of the stochastic quasi-steady-state approximation in open
  biochemical reaction networks", J. Chem. Phys. 135:181103 (2011), [arXiv:1110.6617](https://arxiv.org/abs/1110.6617).
  Thomas, Straube, Grima, "The slow-scale linear noise approximation", BMC Syst. Biol. 6:39 (2012),
  10.1186/1752-0509-6-39.
- Kim, Josić, Bennett, "The validity of quasi-steady-state approximations in discrete stochastic
  simulations", Biophys. J. 107:783 (2014), [arXiv:1406.2244](https://arxiv.org/abs/1406.2244); "The
  relationship between stochastic and deterministic quasi-steady state approximations", BMC Syst.
  Biol. (2015), 10.1186/s12918-015-0218-3.
- Eilertsen, Schnell, "On the validity of the stochastic quasi-steady-state approximation in open
  enzyme catalyzed reactions", [arXiv:2103.10566](https://arxiv.org/abs/2103.10566) (2021). Song,
  Lee, Kim, "Validity of the total quasi-steady-state approximation in stochastic biochemical
  reaction networks", [arXiv:2503.00776](https://arxiv.org/abs/2503.00776) (2025).
- Haseltine, Rawlings, J. Chem. Phys. 117:6959 (2002), 10.1063/1.1505860. Salis, Kaznessis,
  "Accurate hybrid stochastic simulation of a system of coupled chemical or biochemical reactions",
  J. Chem. Phys. 122:054103 (2005).
- Hepp, Gupta, Khammash, "Adaptive hybrid simulations for multiscale stochastic reaction networks",
  J. Chem. Phys. (2015; volume not re-checked), [arXiv:1402.3523](https://arxiv.org/abs/1402.3523).
- Duncan, Erban, Zygalakis, "Hybrid framework for the simulation of stochastic chemical kinetics",
  J. Comput. Phys. 326:398 (2016), 10.1016/j.jcp.2016.08.034, [arXiv:1512.03988](https://arxiv.org/abs/1512.03988).
- Ganguly, Altıntan, Koeppl, "Jump-diffusion approximation of stochastic reaction dynamics: error
  bounds and algorithms", Multiscale Model. Simul. 13(4):1390 (2015), [arXiv:1409.4303](https://arxiv.org/abs/1409.4303).
  Altıntan, Koeppl, "Hybrid master equation for jump-diffusion approximation of biomolecular reaction
  networks", BIT Numer. Math. (2020), [arXiv:1809.01210](https://arxiv.org/abs/1809.01210).
- Marchetti, Priami, Thanh, "HRSSA — efficient hybrid stochastic simulation for spatially
  homogeneous biochemical reaction networks", J. Comput. Phys. 317 (2016).
- Trindade, Zygalakis, hybrid tau-leap without an explicit fast/slow split, [arXiv:2401.09097](https://arxiv.org/abs/2401.09097) (2024).
- Rathinam, Petzold, Cao, Gillespie, "Stiffness in stochastic chemically reacting systems: the
  implicit tau-leaping method", J. Chem. Phys. 119:12784 (2003).
- Auger, Chatelain, Koumoutsakos, "R-leaping", J. Chem. Phys. 125:084103 (2006). Cai, Xu, "K-leap
  method", J. Chem. Phys. 126:074102 (2007). Lipková et al., "S-leaping",
  [arXiv:1802.00296](https://arxiv.org/abs/1802.00296).
- Lester, Yates, Giles, Baker, "An adaptive multi-level simulation algorithm for stochastic
  biological systems", J. Chem. Phys. 142, issue 2 (2015), 10.1063/1.4904980. Moraes, Tempone,
  Vilanova, "Multilevel hybrid Chernoff tau-leap", [arXiv:1403.2943](https://arxiv.org/abs/1403.2943).
- Sneddon, Faeder, Emonet, "Efficient modeling, simulation and coarse-graining of biological
  complexity with NFsim", Nat. Methods 8:177 (2011), 10.1038/nmeth.1546.
- Gupta, Schwab, Khammash, "DeepCME", PLoS Comput. Biol. 17:e1009623 (2021). Sukys, Öcal, Grima,
  "Approximating solutions of the chemical master equation using neural networks" (Nessie), iScience
  (2022). Badolle, Theuer, Fang, Gupta, Khammash, SDnet, [arXiv:2512.06294](https://arxiv.org/abs/2512.06294) (2025).

### Other sources consulted (December 2026)

- Bobadilla, Othmer et al., stochastic QSSA analysis: <https://www-users.cse.umn.edu/~othmer/papers/Bobadilla:2020:SQA.pdf>
- Kan, Lee, Othmer, multi-time-scale analysis: <https://www-users.cse.umn.edu/~othmer/papers/Kan:2016:MTS.pdf>
- Statistical abstraction via QSSA and quasi-equilibrium (Bortolussi et al.): <https://iris.cnr.it/retrieve/9231aa90-13fa-47bd-a53d-d89a3b3957e2/prod_424141-doc_157709.pdf>
- Erban group, adaptive hybrid notes: <https://people.maths.ox.ac.uk/%7Eerban/papers/paperARK.pdf>
- Tensor-train CME for parameter inference: <https://tuprints.ulb.tu-darmstadt.de/26628/1/034102_1_online.pdf>
- Bayesian inference for jump-diffusion approximations: [arXiv:2304.06592](https://arxiv.org/abs/2304.06592)
- Robust multilevel Monte Carlo with R-leap levels (Lester et al.): [arXiv:1707.09284](https://arxiv.org/abs/1707.09284)
- Multilevel adaptive reaction-splitting: [arXiv:1406.1989](https://arxiv.org/abs/1406.1989)
- Slow-scale split-step tau-leap for stiff systems: [arXiv:1709.08004](https://arxiv.org/abs/1709.08004)
- Exact tau-leaping (Solan & Getz): [arXiv:2509.12631](https://arxiv.org/abs/2509.12631)
- BioNetGen 2.2 (NFsim interface): [arXiv:1507.03572](https://arxiv.org/abs/1507.03572)
