# Choosing a ZC706 FPGA image

Start with the workload. A higher server version can add a feature,
change the clock or move work between the ARM and FPGA. It does not
guarantee faster simulation.

| Workload | Start here | Why |
|---|---|---|
| Small, well-mixed model | [Direct W5 or W5b](#direct-and-spatial-images) | Multiple independent lanes. Use W5b for supported affine sources or count thresholds. |
| Small model with Hill, Michaelis-Menten or other laws of one species count | [Rate-table image](rational_lane.md), `rt6` | Up to six such laws. The supervisor selects it for a model that has them ([what qualifies](rational_lane.md#in-the-supervisor)). |
| The same with laws of several counts (changing enzyme, competitive inhibition), or with such laws in a growing cell | [Weighted-sum image](rational_lane.md#laws-of-several-counts), `ws6` | One lane fewer. The supervisor selects it when `rt6` does not cover the model. |
| Local reactions on a voxel grid | [Voxel or refined voxel](#direct-and-spatial-images) | Four spatial lanes. The refined image can subdivide the first step. |
| Static model beyond direct geometry, up to 4,096 reactions and 512 species | [W7 v10](#resident-w7-images) | Five autonomous lanes keep the whole model on chip. Up to 320 trajectories can run concurrently. |
| Larger static model, up to 61,440 reactions and 4,096 species | [W7 v27 or v28](#ddr-capacity-and-selection) | Let the supervisor choose between the higher clock and tighter low-copy bounds. |
| Evaluate static repair optimizations | [W7 v29 or v30](#ddr-release-directory) | Per-block instrumentation, overlapping scans and parallel repair. Compare on your model before changing the preference. |
| Time-varying volumes | [W7 v31–v34](#time-dependent-and-repeated-workloads) | Choose the time discretization or thinning method first. |
| Repeated ensembles, model switches or parameter fitting | [W7 v35–v40](#time-dependent-and-repeated-workloads) | Use prepared plans. Start with v40, compare v39 for short calls. |

These are storage ceilings. The compiler also checks the reaction
representation, numerical ranges, graph layout and output requirements.
W7 accepts runtime model data. For example, the [extended format](w7_ddr_ext.md)
allows up to four distinct species **per reaction** across factors and
changes, total order up to four and 24-bit populations. Lane count
measures parallelism across trajectories. It does not multiply the
capacity of a single coupled model.

## Identify a bundle

A **bundle** pairs the FPGA bitstream with PS7 startup Tcl, an ARM
server executable, its version, the image ID and a SHA-256 manifest.
The [release registry](../ssafpga/images.py) lists **46 bundles and 40
distinct FPGA IDs**. The W7 version below is the ARM server version.
System roadmap numbers such as [system v19](v19_board.md) are separate.

* **v30–v32** use the same PL bitstream `55CA0101`.
* **v33–v37** use the same PL bitstream `55CB0101`.
* **v9** has two different bitstreams with the same server version.

Use **both image ID and server version** to identify W7. Do not swap
ELFs between directories. A switch between two protocols on the same
bitstream can still require a board restart.

```sh
ssafpga images
ssafpga images --json
ssafpga supervise MODEL T --devices board --plan-only
```

The inventory checks the local store offline. JSON includes `server` on
verified rows, plus `name`, `image_id`, `status` and `path`. Verification
checks files and metadata. It does not exercise hardware or identify the
currently running server. Missing optional releases are allowed. Unregistered
directories, including old standalone builds, are outside this inventory.
The plan command checks a specific workload without loading an image.
See [installation and archiving](../stage3/README.md#saved-10g-images).

To identify a running server without reprogramming it, use the configured
10G interface from a Python environment with the solver installed.

```python
from ssafpga import images, net

link = net.Link()
try:
    image_id = link.info()["image_id"]
    server = link.words(net.A_VERSION, 1)[0]
    print(f"{image_id:08X}", server, images.identify(image_id, server))
finally:
    link.close()
```

## Direct and spatial images

The direct rows give lane count × reactions × species. Each direct lane
interleaves 64 trajectories. W5 supports the [timeline features](board_tier1.md).
Where W5 can handle the job, it normally offers more lanes. W5b adds
supported time-dependent sources and state events. The [spatial rows](voxel_lane.md)
give the local reaction geometry. The old ten-lane JTAG build predates
the current 10G interface.

| Bundle | Image ID | Server | Geometry and feature |
|---|---|---|---|
| `img_9x16x16_net` | `55A10910` | v5 | 9 × 16 × 16, W5 |
| `img_7x24x16_net` | `55A10718` | v5 | 7 × 24 × 16, W5 |
| `img_5x32x16_net` | `55A10520` | v5 | 5 × 32 × 16, W5 |
| `img_8x16x16_w5b_net` | `55A30810` | v5 | 8 × 16 × 16, W5b |
| `img_6x24x16_w5b_net` | `55A30618` | v5 | 6 × 24 × 16, W5b |
| `img_5x32x16_w5b_net` | `55A30520` | v5 | 5 × 32 × 16, W5b |
| `img_8x16x16_rt6_net` | `55A40810` | v5 | 8 × 16 × 16, W5b with six [rate tables](rational_lane.md) per lane |
| `img_7x16x16_ws6_net` | `55A50710` | v5 | 7 × 16 × 16, W5b with six [tables of weighted sums](rational_lane.md#laws-of-several-counts) per lane |
| `img_vx4x16x16_net` | `55A10410` | v4 | 4 × 16 × 16, original voxel ensemble |
| `img_vx4x16x16_refined_net` | `55A20410` | v4 | 4 × 16 × 16, first-step refinement |

## Resident W7 images

The [resident design](w7_design_b.md) uses 64 slots per lane. Each
lane works on the same 4,096-reaction, 512-species maximum model.
The ordinary `board_b` path tries v10, v9 shared, v9 private, v8 and
then v7 for compatible models outside the direct geometry. The v6
scan image is a historical control.

| Bundle | Image ID | Server | Distinguishing feature |
|---|---|---|---|
| `img_w7_1x4096_net` | `55B20100` | v6 | One lane, FPGA live-slot scan, ARM tree repair |
| `img_w7_1x4096_repair_net` | `55B30101` | v7 | One lane, FPGA scan and tree repair |
| `img_w7_4x4096_net` | `55B40401` | v8 | Four lanes, up to 256 trajectories, paged results |
| `img_w7_5x4096_net` | `55B50501` | v9 | Five lanes, private descriptor and dependency tables |
| `img_w7_5x4096_shared_net` | `55B50502` | v9 | Two pairs share read-only tables, fifth lane has its own |
| `img_w7_5x4096_auto_net` | `55B60501` | v10 | Autonomous five-lane service, fewer ARM interventions |

## DDR capacity and selection

One hierarchical selector serves **up to 16 interleaved trajectories**.
The model is divided into blocks. A resident block has an on-chip
selector subtree. Other blocks are still part of the same stochastic
process. A miss requires a cold lookup. Extra blocks increase model
capacity without adding independent simulation lanes.

| Server | Reactions | Species | Resident blocks | Solver clock |
|---|---:|---:|---:|---:|
| v11 | 32,768 | 2,048 | 1 | 200 MHz |
| v12–v15 | 32,768 | 2,048 | 4 | 200 MHz |
| v16–v17 | 40,960 | 2,048 | 5 | 200 MHz |
| v18–v26 | 61,440 | 2,048 | 5 | 200 MHz |
| v27 | 61,440 | 4,096 | 5 | 200 MHz |
| v28–v40 | 61,440 | 4,096 | 5 | 166.67 MHz |

The [ordinary W7 supervisor](../ssafpga/engines.py) uses DDR when
either resident dimension is exceeded. Its [ranking](../ssafpga/w7.py)
prefers v27 for dense models and v28 for sparse ones, then tries the
other and the remaining eligible archives in the fallback order defined
by `w7.DDR_IMAGES`. For example, v24 precedes v25 because of the
[reported v25 fault](w7_ddr_compact.md). It checks
capacity and archive availability before selecting a release. The
[activity classifier](w7_activity.md) considers mutable reactant
populations and can use reaction activity for mixed networks. Sparse
bounds are available on v28 and later. A sparse-capable image can also
run with legacy bounds.

* Set `SSA_W7_OVERLAP=1` to prefer v29 or `SSA_W7_PARALLEL=1` to
  prefer v30. v30 takes precedence if both are set. Remove the variables
  to return to the ordinary policy.
* The [exact batch adapter](v19_board.md) separately compares eligible
  families and amortizes switching cost over `board_runs`. Its
  `--board-image ddr` selects a family. Use `--board-image loaded`
  to restrict this adapter to a compatible live server.
* A manual loading command does not pin the next automatic job to
  that version. A cold image change uses JTAG for startup. The jobs
  and results use 10G UDP.

## DDR release directory

Each row links to the corresponding design or measurement report.
**PL** is the `design_b` argument of [build_image.tcl](../stage3/synth/build_image.tcl).
**ARM** is the switch for [build_ssab.ps1](../stage3/arm/build_ssab.ps1).
**Run** selects the release in [run_w7_ddr.py](../stage3/run_w7_ddr.py).
With no release switch the diagnostic script runs v11. Its `--auto` flag means
v13 autonomous repair, independent of supervisor image selection.
[bench_w7_ddr.py](../stage3/bench_w7_ddr.py) shares these switches
and defaults to v13.
For v31–v32 and v34–v37 the ARM build takes the verified PL files
from the v30 and v33 archives respectively.

| Bundle | Image ID | Server | PL | ARM | Run | What changed |
|---|---|---|---:|---|---|---|
| `img_w7_ddr_net` | `55B70101` | [v11](w7_design_b.md#ddr-backed-selection) | 2 | `-Paged` | — | PS DDR hierarchy, ARM proposals and one pinned subtree |
| `img_w7_ddr_pl_net` | `55B80101` | [v12](w7_design_b.md#ddr-proposal-engine) | 3 | `-Proposals` | `--proposals` | FPGA draws, selection and acceptance, ARM misses and repair |
| `img_w7_ddr_auto_net` | `55B90101` | [v13](w7_ddr_auto.md) | 4 | `-Autonomous` | `--auto` | Autonomous FPGA bound repair, cached model and adaptive pins |
| `img_w7_ddr_hp_net` | `55BA0101` | [v14](w7_ddr_hp.md) | 5 | `-Direct` | `--hp` | Direct FPGA reads from PS DDR through HP0 |
| `img_w7_ddr_mig_net` | `55BB0101` | [v15](w7_ddr_mig.md) | 6 | `-Mig` | `--mig` | PL DDR3 for cold descriptors and dependencies, thermal recalibration |
| `img_w7_ddr_pipe_net` | `55BC0101` | [v16](w7_ddr_pipe.md) | 7 | `-Pipe` | `--pipe` | Pipelined reads, dependency prefetch and five resident subtrees |
| `img_w7_ddr_flow_net` | `55BD0101` | [v17](w7_ddr_flow.md) | 8 | `-Flow` | `--flow` | Overlapping proposal rounds, scheduler cycle counters |
| `img_w7_ddr_wide_net` | `55BE0101` | [v18](w7_ddr_wide.md) | 9 | `-Wide` | `--wide` | Larger address space and concurrent cold searches |
| `img_w7_ddr_prefetch_net` | `55BF0101` | [v19](w7_ddr_prefetch.md) | 10 | `-Prefetch` | `--prefetch` | Concurrent repair metadata and dependency reads |
| `img_w7_ddr_pair_net` | `55C00101` | [v20](w7_ddr_pair.md) | 11 | `-Pair` | `--pair` | Two-way cold search |
| `img_w7_ddr_quad_net` | `55C10101` | [v21](w7_ddr_quad.md) | 12 | `-Quad` | `--quad` | Four-way cold search |
| `img_w7_ddr_burst_net` | `55C20101` | [v22](w7_ddr_burst.md) | 13 | `-Burst` | `--burst` | Eight-way cold search, pipelined repair and indexed rate updates |
| `img_w7_ddr_ii2_net` | `55C30101` | [v23](w7_ddr_ii2.md) | 14 | `-II2` | `--ii2` | Two-clock repair pipeline and stall counters |
| `img_w7_ddr_window_net` | `55C40101` | [v24](w7_ddr_window.md) | 15 | `-Window` | `--window` | 32-token metadata window with seven read credits |
| `img_w7_ddr_compact_net` | `55C50101` | [v25](w7_ddr_compact.md) | 16 | `-Compact` | `--compact` | Compact repair records and 16-group selection. See the reported fault |
| `img_w7_ddr_guard_net` | `55C60101` | [v26](w7_ddr_guard.md) | 17 | `-Guard` | `--guard` | First-fault capture, gated memory and earlier cold selection |
| `img_w7_ddr_ext_net` | `55C70101` | [v27](w7_ddr_ext.md) | 18 | `-Ext` | `--ext` | 4,096 species and batched result handling |
| `img_w7_ddr_sparse_net` | `55C80101` | [v28](w7_ddr_sparse.md) | 19 | `-Sparse` | `--sparse` | Selectable low-copy bounds at 166.67 MHz |
| `img_w7_ddr_overlap_net` | `55C90101` | [v29](w7_ddr_overlap.md) | 20 | `-Overlap` | `--overlap` | Overlap population scans with repair and expose per-block counters |
| `img_w7_ddr_parallel_net` | `55CA0101` | [v30](w7_ddr_parallel.md) | 21 | `-Parallel` | `--parallel` | Bypass provably zero products and run parallel repair arithmetic |
| `img_w7_ddr_volume_net` | `55CA0101` | [v31](w7_volume.md) | 21 | `-Volume` | `--volume` | ARM applies interval-averaged rates and rebuilds trees |
| `img_w7_ddr_incremental_net` | `55CA0101` | [v32](w7_boundary.md) | 21 | `-Incremental` | `--incremental` | Incremental rate and tree updates at volume boundaries |
| `img_w7_ddr_thin_net` | `55CB0101` | [v33](w7_boundary.md) | 22 | `-Thin` | `--thin` | FPGA tests time-dependent acceptance at the candidate time |
| `img_w7_ddr_envelope_net` | `55CB0101` | [v34](w7_envelope.md) | 22 | `-Envelope` | `--envelope` | Adaptive thinning envelopes and faster compilation |
| `img_w7_ddr_groups_net` | `55CB0101` | [v35](w7_groups.md) | 22 | `-Groups` | `--groups` | ARM queues groups of trajectories in one 10G job |
| `img_w7_ddr_compiled_net` | `55CB0101` | [v36](w7_compiled.md) | 22 | `-Compiled` | `--compiled` | Persistent compiled plans and descriptor caching |
| `img_w7_ddr_resident_net` | `55CB0101` | [v37](w7_resident.md) | 22 | `-Resident` | `--resident` | Up to 16 packed models in PS DDR and incremental rate patches |
| `img_w7_ddr_offset_net` | `55CC0101` | [v38](w7_offset.md) | 23 | `-Offset` | `--offset` | Write changed descriptor pairs at arbitrary PL DDR addresses |
| `img_w7_ddr_restore_net` | `55CD0101` | [v39](w7_restore.md) | 24 | `-Restore` | `--restore` | Restore only affected selector groups and population slots |
| `img_w7_ddr_rapid_net` | `55CE0101` | [v40](w7_rapid.md) | 25 | `-Rapid` | `--rapid` | 42-clock proposal rounds and earlier dependency prefetch |

## Time-dependent and repeated workloads

Changing the ARM server can change the numerical method or how
much work is sent in one job, even when the FPGA ID stays fixed.

| Need | Interface and release |
|---|---|
| Reproduce the interval-average approximation | [v31](w7_volume.md) uses `w7_volume.compile_model`. [v32](w7_boundary.md) updates only changed parts at boundaries. Using more windows can reduce discretization error at additional setup cost. |
| Evaluate the supported volume law at proposal time | [v33](w7_boundary.md) uses `w7_thinning.compile_model`. [v34](w7_envelope.md) adapts the bounding intervals with `w7_envelope.compile_model`. Thinning still uses fixed-point arithmetic. |
| Reduce host round trips | [v35](w7_groups.md) batches up to 256 groups after interval selection settles. The FPGA still has 16 slots. |
| Reuse compiled plans across calls | [v36](w7_compiled.md) enables the compiled cache by default. |
| Alternate networks or fit rates on the same layout | [v37](w7_resident.md) adds the model pool and `plan.with_rates(...)`. [v38](w7_offset.md) avoids rewriting an entire prefix for a late descriptor change. |
| Restart from the same initial state many times | [v39](w7_restore.md) reduces setup writes. [v40](w7_rapid.md) also speeds proposal generation and bound repair. |

### Compare versions on the board

The following command **can reprogram the board**. Use an idle board
with the 10G link configured and the BCR benchmark data available.
It runs a static check of v40. Replace `--rapid` with the switch in
the directory to check a different DDR release. To return to a previous
DDR bundle, use its switch with `--load` (omit the switch for v11).

```sh
python stage3/run_w7_ddr.py --rapid --load --slots 16 --repeats 1
```

For prepared ensembles, the default of `w7_envelope.compile_model`
is v34. Pass a matching variant explicitly for v35–v40. Given a
supported model, horizon and volume laws, prepare the v40 plan with

```python
from ssafpga import images, w7_envelope

plan = w7_envelope.compile_model(model, horizon, laws, variant=images.W7_DDR_RAPID)
```

See the [paired v39/v40 procedure](w7_rapid.md#reproduction) for
timing switches, repeats and edits. On that tested workload v40 improved
pooled end-to-end throughput by 12.0%. Two-rate edits on Lu and Jia
were slower on average. Include compilation, cold loading and staging
when they matter to your own workflow. A warm device rate alone cannot
predict the elapsed time of a single call.
