# Exact batches on the ZC706 for system v19

The [v19 board adapter](../ssafpga/v19_board.py) runs exact RSSA batches
on an idle W7 DDR image with a matching ARM server over 10G. The
supervisor decides when to stop or whether to accept an approximation.
No new bitstream is required. The board path never reprograms the ZC706.

## Supported jobs

- Use a W7 DDR release from server version 13 through 21. The adapter
  checks live identity, geometry, server version and idle status. It uses
  the W7 model compiler and the reaction and species limits of the loaded
  release. A static, nonspatial mass-action problem with only the final
  observation time is required.
- Arbitrary positive batch sizes are allowed. Every job carries 1 to 16
  independent stream starts. A 75-path cap with an initial batch of 32
  produces looks at 32, 64 and 75. The last job uses 11 slots. No extra
  trajectories are launched to complete a group.
- Use a Design A timeline image through the ordinary supervisor for
  fixed-size grid work. Its ordinary refill path continues slot RNG
  states and rounds the number of paths to lane groups. The v19 adapter
  excludes those images. Select CPU or GPU for multi-time v19 jobs.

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

Each returned W7 chunk records its exact trajectory count, seed, first
stream, accepted events, job count, last group size, model upload time,
table reuse, retries and recalibrations. Use accepted events for throughput
and energy per event. The statistical intervals describe sampling error
for the implemented fixed-point process. They do not bound numerical
error relative to the real-valued reaction rates.

[Offline tests](../tests/test_v19_board.py) exercise the supervisor with a
simulated mailbox. The earlier [standalone board assessment](v19_accelerators.md)
describes the bit-exact C comparisons over 10G.
