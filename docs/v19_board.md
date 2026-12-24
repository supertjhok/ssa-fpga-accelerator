# Exact batches on the ZC706 for system v19

The [v19 board adapter](../ssafpga/v19_board.py) supports exact stopping,
independent checks and fallback on an idle 10G server. Inputs must be
plain, static mass action with a single terminal observation. All jobs,
model transfers, polling and results use 10G. See the
[W7 DDR3 measurements](w7_ddr_quad.md) for method and timing details.

## Image choice

The adapter reads the installed release catalog and the live image ID,
geometry, server version and idle state. For models beyond direct-lane
capacity, `board_image="auto"` first selects the DDR version by initial
copy number, as described below. It ranks compatible families by
estimated execution time plus image load time
divided by `board_runs` (default 1). This number expresses expected
reuse. It does not submit extra ensembles. The device comparison still
charges the first call for the full load. Estimates are priors for this
board, including a conservative 100 seconds per switch. Actual load
times depend on tool startup.

- `loaded` restricts execution to the live image and prevents switching.
- `direct` selects a saved Design A variant with 5–9 lanes. Each lane
  accepts 64 fresh trajectories. This path requires at most 32 reactions,
  16 species, order two, positive rates and 17-bit starting populations.
  The image-specific reaction limit can be lower. The record DMA mode
  emits one result per slot with a refill budget of zero. Every job
  reloads the RNG starts. The ARM returns grouped moments plus a record
  count per slot. Any flag or missing or duplicate record rejects the job.
- `array` selects a resident W7 array with four or five lanes. Up to
  4,096 reactions, 512 species and order four can fit. Each active lane
  runs 64 fresh paths. The ARM returns one page per group.
- `ddr` selects [W7 DDR versions 13–40](fpga_images.md), with capacity determined by
  the release. One group accepts 1–16 fresh streams including partial
  tails. This family covers unaligned schedules. Prefer
  [v28](w7_ddr_sparse.md#selection-and-compatibility) when the median
  positive count times the occupied fraction of mutable reactants is ≤ 8.
  Otherwise prefer [v27](w7_ddr_ext.md) unless the [activity check](w7_activity.md)
  predicts a sparse advantage on networks of 512 reactions or more.
  Use the other compatible version
  if the preferred bundle is unavailable, then consider the remaining candidates.
  Versions 28 and later support sparse bounds. A switch can dominate a short run.
  Use `loaded` to keep the current compatible image.

Every incremental look and possible fallback size must fit the chosen
family. The supervisor never pads an ensemble. A 4,096-path direct run
uses seven full nine-lane jobs and one lane for the final 64. A 1,000-path
check requires DDR or another device. The ordinary fixed-ensemble refill
path remains separate.

Planning alone never switches images. On dispatch the supervisor checks
the old and target archives, verifies idle status again and uses the
existing one-time programming and ARM bootstrap over JTAG for an image
change. It verifies the new server over 10G and attempts rollback on
failure. There is no JTAG job or data-transfer fallback. Use
`--board-image loaded` for exclusively 10G operation with no bootstrap.
Inspect `result.profile["board_images"]` for candidates and
`result.chunks` for `direct` or `w7` telemetry.

## Reproducibility and checks

The supervisor advances the starting stream index by the exact number of
paths consumed in each batch. Each job receives explicit xoroshiro states.
Reproduce a run with the same model, seed, stream offsets, group sizes
and board version. Shared bound repair can change how many random draws
a stream consumes when its group composition changes.

The adapter checks group size, returned populations and the accepted
event count. Every nonempty group contributes to the same interleaved
jackknife groups as the ordinary W7 path. Population buffering is limited
to 1,024 trajectories at a time. The run fails on invalid or incomplete
results. The model is uploaded again only when the firmware explicitly
rejects its identity before sampling. The existing DDR transport handles
a confirmed thermal discard and replay. Ambiguous execution failures
propagate to the caller.

Each returned DDR chunk records its exact trajectory count, seed, first
stream, accepted events, job count, last group size, model upload time,
table reuse, retries and recalibrations. Use accepted events for throughput
and energy per event. The statistical intervals describe sampling error
for the implemented fixed-point process. They do not bound numerical
error relative to the real-valued reaction rates.

[Offline tests](../tests/test_v19_board.py) exercise the supervisor with a
simulated mailbox. The earlier [standalone board assessment](v19_accelerators.md)
describes the bit-exact C comparisons over 10G.
