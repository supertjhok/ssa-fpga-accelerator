# W7 direct FPGA reads from PS DDR

The v14 image `55BA0101` uses the ZC706's 64-bit S_AXI_HP0 port to
read model setup commands and reaction descriptors. The ARM stages the
model and returns counts. The FPGA handles selection, random draws,
acceptance, population updates and bound repairs, including proposals
that miss all four resident blocks.

## ZC706 results over 10G

The largest gains occurred when proposals missed the resident blocks.
With one BCR block resident, v14 served 178,768 misses directly, avoided
120 ARM subtree refreshes and raised staged throughput from 5.59 to
14.64 million accepted events/s. With all active blocks resident, the
simulation took the same 200.618 ms on both images. The faster setup
still reduced staged latency.

The measurements below used the same physical board at 200 MHz, seed 73,
16 streams, T = 0.1 and the same 11-block BCR layout. All jobs processed
5,473,684 proposals and accepted 4,428,967 events. Each cell shows v13
followed by v14. Times are seconds. Repeats are medians of four warm runs.

| Resident blocks | Misses | Simulation | Staged 10G job | First file to JSON | Repeat file to JSON | Repeat throughput ratio |
|---|---:|---:|---:|---:|---:|---:|
| 0 ([v13](../study/results/w7_hp_13_none.json), [v14](../study/results/w7_hp_14_none.json)) | 5,473,684 | 10.121 → 2.948 | 10.158 → 2.961 | 13.285 → 6.044 | 10.534 → 3.340 | **3.15×** |
| 1 ([v13](../study/results/w7_hp_13_one.json), [v14](../study/results/w7_hp_14_one.json)) | 178,768 | 0.753 → 0.288 | 0.793 → 0.302 | 4.177 → 3.412 | 1.160 → 0.673 | **1.72×** |
| 2 ([v13](../study/results/w7_hp_13_two.json), [v14](../study/results/w7_hp_14_two.json)) | 11,055 | 0.232 → 0.207 | 0.277 → 0.220 | 3.778 → 3.337 | 0.668 → 0.606 | **1.10×** |
| 4 adaptive ([v13](../study/results/w7_hp_13_bcr.json), [v14](../study/results/w7_hp_14_bcr.json)) | 0 | 0.201 → 0.201 | 0.230 → 0.216 | 3.490 → 3.630 | 0.610 → 0.639 | **0.95×** |

Simulation includes all repairs and misses. Staged wall time additionally
includes setup, polling, readout and 10G transfers for the submitted job.
Direct end-to-end time starts in a running interpreter before model parsing
and includes compilation or cache lookup, residency selection, any upload,
the job, mean and variance computation and JSON serialization. Every series
starts with a private empty host cache and a forced upload. Timers exclude
image changes and independent C validation. Repeated seeds isolate overhead.
The first time in each series is a single observation.

Both adaptive runs pinned blocks 0, 8, 3 and 6. Median table setup fell
from 18.764 to 2.390 ms. The warm command list was 1,271,424 bytes.
The first repeat built it and the next three reused its body. The initial
four-repeat series had more host overhead on v14, including 106 ms
for cache lookup and planning versus 87 ms on v13. A faster board job
does not guarantee an improvement in total time.

### Four-block follow-up

We repeated the four-block comparison in reverse order with 20 warm runs
per image. The [v13](../study/results/w7_hp_13_bcr20.json) and
[v14](../study/results/w7_hp_14_bcr20.json) staged medians were
231.974 and 212.536 ms, or **19.09 and 20.84 million accepted events/s**.
This is a 9.15% throughput gain. The first file-to-JSON runs took 3.249
and 3.319 s. Repeated medians were 618 and 609 ms, or 7.16 and 7.27
million events/s. The ranges overlapped (596–638 and 584–643 ms).
The small 1.5% difference reversed sign between series, so there is
no consistent four-block file-to-JSON gain. The benchmark includes
model parsing and cached model reconstruction on every call.

The full [v13](../study/results/w7_hp_13_supervisor.json) and
[v14](../study/results/w7_hp_14_supervisor.json) supervisor trials include
eligibility, scheduling, the 1.5 s idle power baseline and complete result
serialization. First times were 5.911 and 5.457 s, with repeat medians
of 2.660 and 2.587 s. Means and variances agreed with C within 3.46e-9.

Two controls used eight streams and deliberately smaller blocks. The
supervisor normally sends these models to the five-lane v10 image.

| Model | T | Block size | Misses | Staged v13 → v14 | Repeated file to JSON |
|---|---:|---:|---:|---:|---:|
| multisite2 ([v13](../study/results/w7_hp_13_multi.json), [v14](../study/results/w7_hp_14_multi.json)) | 1 | 64 | 15,202 | 89.5 → 58.4 ms | 113.0 → 79.3 ms |
| egfr_net ([v13](../study/results/w7_hp_13_egfr.json), [v14](../study/results/w7_hp_14_egfr.json)) | 0.1 | 256 | 131 | 28.1 → 26.0 ms | 94.2 → 98.0 ms |

## Data path

```mermaid
flowchart LR
    PC[Python supervisor] <-->|10G UDP| MB[Mailbox]
    MB <--> ARM[ARM server]
    ARM -->|cache flush| DDR[(PS DDR)]
    ARM -->|GP0 doorbell| RD[HP0 reader]
    DDR -->|128 B setup bursts| RD
    DDR -->|16 B descriptor| RD
    RD -->|configuration| PL[FPGA state and selectors]
    PL -->|resident| RX[Acceptance and commit]
    PL -->|miss| C[Group and leaf search]
    C -->|flat reaction index| RD
    RD -->|cold descriptor| RX
    RX -->|bound exit| R[Dependency repair]
    R -->|mass deltas| PL
    R -->|group deltas| C
    RX -->|final populations via GP0| ARM
```

FDFD_PE_ZC706 uses both the PL SODIMM for streaming fields and a
[PS DMA design](w7_design_b.md#where-ddr-helps) in
`boards/zc706/synth/zc706_ps_dma_bd.tcl`. SSA follows the latter path.
The existing interconnect converts AXI4 to the Zynq AXI3 interface.
No MIG controller or second copy of the uploaded model on the SODIMM is needed.
The HP0 master issues one request at a time. This matches the serialized
cold replay schedule but limits performance when many streams miss.

### Setup

The [ARM server](../stage3/arm/ssab_proposals.h) converts the staged model
to an aligned array of 128-bit reaction descriptors and a setup list.
Each 64-bit setup beat holds a 32-bit data word and a register index in
bits 37–32. Zero padding rounds the list to 16 beats. The FPGA plays the
list into the same initialization logic as the earlier GP0 writes.
Each burst is naturally aligned, so it stays inside one 4 KiB page.
The ARM flushes the noncoherent buffers and issues a data synchronization
barrier before launch. The FPGA only reads these arrays.

A warm run restores changed masses, group sums and resident banks from
initial values. If the preceding warm list has the same dirty bitmap,
pin assignment and stream count, the ARM rewrites and flushes only the
job and RNG prefix. The FPGA still reads the complete list. Uploads,
software runs and job failures invalidate reuse. Slot clocks, counts,
bounds, selection counters and streams restart for every job.

### Misses

The [selector](../stage2/rtl/lane_b_ddr_hp.sv) stores one sum for every
64 consecutive leaves of each block. The [repair pipeline](../stage2/rtl/lane_b_ddr_repair.sv)
updates that sum with the same delta as the global tree. After draining
the hot pipeline, the FPGA walks at most 64 group sums and 64 current
masses. It subtracts weights until a borrow, skipping empty intervals
and advancing on equality. The mass RAM is shared with repair, which
starts only after pending misses finish. The selected flat index addresses
a two-beat descriptor read. The saved acceptance draw and exact mass
enter the normal pipeline. No random number is redrawn. No updated mass
or tree needs to cross the ARM interface during simulation.

| GP0 word | Purpose |
|---|---|
| 30 | Setup command with block ID in bits 22–16 and first flat index in bits 14–0. Clears the block's cold count. |
| 31 | Setup command with group index `block*64+group`. Words 16 and 17 hold the initial sum. |
| 128 | Write descriptor base. Read completed descriptor reads. |
| 129 | Write setup list base. |
| 130 | Write number of 128-byte bursts to start loading. |
| 256–383 | Read per-block cold counts. |

v14 retains the tagged v13 program and launch format. The result header
has 18 words. Word 14 reports descriptor reads, 16 gives setup bytes
and 17 indicates prefix reuse. An accelerated job must report one read
per miss. The host checks that count and the selection histogram.
AXI response and burst length errors flag the job. Firmware timeouts
are a last resort if a read never completes.

## Verification

The first route missed setup by 0.168 ns. Registering both candidate
residuals and selecting during the next tree read preserved the original
latency. The final design also registers the AXI return bus and isolates
configuration writes from GP0. The released implementation used 31,643
LUTs, 35,769 flip-flops, 500.5 of 545 BRAM tiles and 86 DSPs. Setup and
hold slack were +0.050 and +0.042 ns. All 64,534 routable nets were routed.
All 436 W7 RAM write-enable checks passed.

XSim exercised 4,694 transactions and 364 cold replays at 16, 5 and 1
streams, including stalls, the last group and leaf, and a changing mass
at address 32,767. Injected read errors and short bursts failed the job.
The [board audit](../study/results/w7_ddr_hp_bcr16.json) covered the
full 128 blocks, 32,768 reactions, 2,048 species and 131,072 dependency
edges. It also checked invalid model tags, transfer order and pin lists.
Every direct benchmark checked event and proposal counts, block selections,
barriers, scans, updates and final populations against deferred C. The
independent seed 79 and 89 audits each checked all 17,952 BCR counts.

The archive round trip took [99.06 s to v13](../study/results/w7_hp_reload_13.json)
and [103.28 s back to v14](../study/results/w7_hp_reload_14.json), including
server and capacity checks. These costs apply only when changing images.
The [post-reload test](../study/results/w7_hp_resume.json) forced one
resident block and reused the setup body with different seeds and stream
offsets. Streams 16–31 and 32–47 required 187,658 and 178,428 descriptor
reads. A switch to five streams with all blocks cold forced 1,707,491
reads. Returning to the original 16 streams reproduced the reference.

## Reproduction

Build in `stage3/build/img_w7_ddr_hp_net` using the same generated
`lane_model_pkg.sv` and board dependencies as [v13](w7_ddr_auto.md#reproduce).
Use `build_image.tcl` arguments `1 2 1 32768 0 5`. From the repository root
run the following with an idle board and the existing ARM BSP.

```powershell
python stage2/sim_w7_ddr.py --hp
./stage3/arm/build_ssab.ps1 -Direct
python stage3/run_w7_ddr.py --hp --slots 16 --repeats 4 --audit-seeds 79 89 --check-capacity --load --archive --output hp-board.json
python stage3/bench_w7_ddr.py --hp --output hp-bcr.json
python stage3/bench_w7_ddr.py --hp --pin-count 1 --output hp-one.json
python stage3/bench_w7_ddr.py --hp --repeats 20 --output hp-bcr20.json
python stage3/bench_w7_ddr.py --hp --supervisor --output hp-supervisor.json
python stage3/bench_w7_ddr.py --hp --model multisite2 --T 1 --slots 8 --capacity 64 --output hp-multi.json
python stage3/bench_w7_ddr.py --hp --model egfr_net --T .1 --slots 8 --capacity 256 --output hp-egfr.json
```

Omit `--hp` on `bench_w7_ddr.py` for a resident v13 board. The v13
`run_w7_ddr.py` flag is `--auto`. Use `--pin-count 0` to force all
descriptors through DDR. The default policy chooses up to four blocks.
