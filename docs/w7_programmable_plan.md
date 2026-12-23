# Fully programmable W7 performance plan

Baseline [W7 v21](w7_ddr_quad.md) runs at 200 MHz with one lane, 16
interleaved trajectories, five resident subtrees and PL DDR3. It accepts
runtime-loaded networks of up to 61,440 reactions and 2,048 species,
subject to the compiler and hardware encoding limits. Retain model
independence, exact rejection SSA, stream reproducibility, 10G transport,
line integrity, temperature monitoring and idle recalibration throughout.

## First parallel experiments

* **A. Bound repair (v22).** Reduce the six-clock repair initiation
  interval. Start with independent updates, check same-node and dependency
  hazards, and use forwarding or combined deltas where needed. Target two
  clocks per update, eventually one where safe. Preserve row boundaries,
  shared bounds and committed mass sums. Check strided and all-resident
  full-width repair separately.
* **B. Concurrent selection (v23).** Queue independent cold searches,
  overlap group, leaf and DRAM work, investigate additional read credits
  and let clean trajectories progress without changing retirement order.
  Compare against a hierarchical prefix structure in distributed RAM.
  Check skewed and diffuse proposal traffic and unaligned groups.
* **C. Supervisor.** Replace v12 residency cost priors with v21 measurements.
  Use MFK before execution and observed proposal, repair, locality and
  replacement costs afterwards. Retain compiled models in sessions,
  update rates and affected tables without rebuilding unchanged topology,
  and measure both single fits and parameter sweeps. Preserve cache identity
  and safe invalidation when the model or numeric format changes.

The workstream numbers are planning labels. Use separate identities for
deployable combinations and keep a verified v21 rollback bundle.

## Follow-on architecture

| Stage | Experiment | Decision criterion |
|---|---|---|
| v24 | Refine partitioning and residency with measured traffic, model initialization, rejection and eviction costs | Lower total time on held-out models and changing rates |
| v25 | Rebalance LUTRAM for upper levels, BRAM for active mutable data, PL DRAM for large immutable records and model storage, PS DDR for communication | Aim to free 100–150 BRAM tiles at 200 MHz without losing throughput |
| v26 | Compare more interleaved contexts with two proposal pipelines sharing banked model memory | Target 100–150 million proposals/s on favorable resident workloads while preserving shared-bound semantics |
| v27 | Page mutable subtrees and population state while retaining block totals locally | Explore 262,144 reactions, 8,192 species and 32–64 streams with order four or higher |

Also evaluate asynchronous submissions, overlapping result transfer,
batched parameter sweeps, checkpoints and multiple models in PL DRAM.

## Evidence and acceptance

Use BCR, EGFR, FcεRI and multisite networks where compatible. Include
full-width decay, strided repair, all-hot repair and maximum-capacity
stress tests. Record exclusions. Verify final populations and work counts
against the matching C implementation, including partial slot counts,
recalibration and recovery. Test the old and new image over the same 10G
link with matched seeds, horizons, layouts and meter windows. Separate PL
execution, staged warm execution, first call and warm end-to-end through
JSON. Report GPP-3323 CH1 gross input per accepted event, retries, thermal
replays, resource use and timing closure. Report proposal counts separately.

The initial targets are 8–12 million accepted events/s on diffuse
61,440-reaction workloads, 60–80 million on favorable resident workloads,
and twice the throughput on repair-intensive work. These are goals.
The v21 traces attribute 52.8% of full-width decay FPGA time to cold waits
and 79.6% of strided repair to service. Halving each phase in isolation
would give about 1.36× and 1.66× FPGA speedups respectively. Reprofile
after each change before committing to further hardware.

## Future study of voltage, frequency and energy per accepted event

Can the ZC706 finish a fixed solver workload with fewer joules by changing
the PL clock and, if supported, the core voltage? Keep this experiment
separate from the sparse-bounds comparison. No power settings have been
changed for this proposal.

* **Frequency.** Zynq provides two writable [FCLK0 divisors in
  UG585](https://docs.amd.com/r/en-US/ug585-zynq-7000-SoC-TRM/Register-FPGA0_CLK_CTRL-Details).
  Begin with separate, timing-checked frequency points at nominal voltage.
  W7 shares FCLK0 with AXI. Check the affected interfaces, crossings,
  timeouts and cycle conversions. Preserve 10G and DRAM reference clocks.
  Consider between-job changes only after verifying the idle transition.
* **Voltage.** The 12 V bench supply feeds onboard regulators. Keep that
  input fixed. [UG954, pp. 75–77](https://docs.amd.com/api/khub/documents/m4fPXowvxKd5JZRfe046WQ/content#page=75)
  describes U48, the nominal 1 V VCCINT rail and ±5% margining. The
  [DS191 recommended range, Table 2](https://docs.amd.com/api/khub/documents/0QG6MaFUXxeum~9JNcCOPw/content#page=3)
  for VCCINT and VCCBRAM on the standard XC7Z045-2 is 0.97–1.03 V.
  The board's −5% margin would be 0.95 V, outside that range even at a
  slower clock. The −2LI has a different rating. Verify board revision,
  device marking, controller configuration, rail sharing and transient
  headroom before considering any voltage experiment. Omit that sweep if
  no finer, documented in-specification control is available.
* **Decision metric.** Compare race-to-idle against reduced frequency
  on full FcεRI, BCR and EGFR. Repeat identical seeds, pins and bounds
  in randomized order, with idle brackets and temperature logs. Verify
  all populations, event and repair counts, 10G integrity and DRAM
  calibration. Report throughput, latency and gross and incremental
  joules per accepted event separately on VCCINT and the 12 V input.
  Include transition overhead. Dynamic power scales approximately with
  voltage squared times frequency. A slower run gives background loads
  longer to consume energy, so the two energy optima can differ.
