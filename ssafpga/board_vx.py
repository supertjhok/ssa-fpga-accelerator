"""Ensembles on the board's voxel-slot lanes (docs/voxel_lane.md §6; stage3/arm/ssajob.c op 11).

A lane's 64 slots are the voxels of one trajectory, so a lane runs its trajectories one after another: the
ARM job server loads every slot's counts and a fresh RNG state, runs the lanes, drains the records (copied,
or folded into moments per grid time, voxel and species) and checks each lane's barrier count. The
diffusion unit's tables, the timeline and the jobs' RNG states are loaded once by the bus program.

Streams (the ensemble's random numbers):
- slot k of the lane whose first trajectory is f: arm_w5.dstream_state(seed, 64 f + k), loaded by the ARM at
  the lane's first trajectory; after that each slot's stream carries on (LOAD_SLOT with bit 8: the RNG is
  kept), so a later trajectory costs only the slots' counts, broadcast to every lane;
- the diffusion and thin-pass jobs of the lane whose first trajectory is f: dstream_state(seed ^ JTAG,
  1024 f + j), loaded with the tables; they carry on from one trajectory of the lane to the next.
Lanes run disjoint trajectory ranges, so no two lanes share a stream.

    setup = setup_program(job, g, cfg, L, lanes)                # once per model: timeline and tables
    p = ensemble_program(job, g, L, ntraj, seed, firsts, mode)  # mode 0 copy, 2 moments
    recs = reference(job, cfg, ntraj, seed, first)              # voxel.py's records, trajectory by trajectory
"""
from __future__ import annotations

import sys

from . import config

for _p in (config.ROOT / "stage1", config.ROOT / "stage2"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import host  # noqa: E402
from sim_diffuse import config_cmds  # noqa: E402
from ssa_model import diffuse as D  # noqa: E402
from ssa_model import voxel as VX  # noqa: E402
from ssa_model.arm_w5 import dstream_state  # noqa: E402

K = 64
JTAG = 0x6A09E667F3BCC908            # the jobs' seeds are drawn from seed ^ JTAG
JOBS_MAX = 1024                       # job indices per lane in the job seeds (the unit holds 64 HM)
RING = (0x1000_0000, 20)


def hopping(job) -> list[int]:
    return [i for i, h in enumerate(job.hop) if h]


def njobs(job) -> int:
    """The unit's RNG memory in use: the diffusion jobs (voxel, hopping species), and more when a thin pass
    takes more species than hop (stage2/sim_voxel.py _jobs)."""
    return K * max(len(hopping(job)), max([0] + [len(sp) for sp in job.div_masks]))


def job_states(seed: int, first: int, J: int) -> list[tuple[int, int]]:
    assert J <= JOBS_MAX
    return [dstream_state(seed ^ JTAG, JOBS_MAX * first + j) for j in range(J)]


def slot_states(seed: int, traj: int) -> list[tuple[int, int]]:
    return [dstream_state(seed, K * traj + k) for k in range(K)]


def x0_slots(job) -> list[list[int]]:
    n = len(job.species)
    return [list(x) for x in job.x0] + [[0] * n for _ in range(K - len(job.x0))]


def table_entries(job) -> list[tuple[int, int, int]]:
    """The diffusion unit's tables (VX_CFG target, address, value), every lane alike: neighbours, leave and
    split maps, tables, the barrier kinds. Not the jobs' RNG states (job_entries: per lane)."""
    dsp = sorted({i for sp in job.div_masks for i in sp})
    e = [(int(op), int(a, 16), int(d, 16)) for op, a, d in
         (l.split() for l in config_cmds(job.shape, job.leave, job.split, job.thin, dsp))]
    e += [(host.VX_NB, v, 0) for v in range(len(job.nbr), K)]       # slots beyond the lattice: no neighbours
    for w in range(len(job.tl.D)):
        nh, div = job.kinds.get(w, (None, False))
        e.append((host.VX_WK, w, (int(div) << 2) | (3 if nh is None else nh)))
    return e


def setup_program(job, g: host.Geometry, cfg, L: int, lanes: int) -> host.Program:
    """Load the model on the lanes in the mask (all of them alike): the timeline and the diffusion unit's
    tables. Lanes keep them across jobs, so an ensemble of the same model needs this once."""
    p = host.Program()
    p.w(host.A_RUN, 0)
    p.poll(host.A_IDLE, (1 << L) - 1, (1 << L) - 1)
    host.load_timeline(p, g, job.cm, job.tl, cfg, job.barriers[-1], lanes)
    host.load_voxel(p, table_entries(job), sum(1 << i for i in hopping(job)), job.nbar, lanes,
                    [sum(1 << i for i in sp) for sp in job.div_masks])
    return p


def ensemble_program(job, g: host.Geometry, L: int, ntraj: int, seed: int, firsts: list[int],
                     mode: int) -> host.Program:
    """An ensemble on lanes 0 .. len(firsts) - 1 (of L), set up by setup_program: lane l runs trajectories
    firsts[l] .. firsts[l] + ntraj - 1. mode 0: every record copied out; 2: moments (job values: (GN + 1) x
    voxels x species)."""
    used = (1 << len(firsts)) - 1
    p = host.Program()
    p.w(host.A_RUN, 0)
    p.poll(host.A_IDLE, (1 << L) - 1, (1 << L) - 1)
    J = njobs(job)
    for l, f in enumerate(firsts):                                   # each lane its own job streams
        p.w(host.A_SEL, 1 << l)
        last: dict[int, int] = {}
        for jx, (s0, s1) in enumerate(job_states(seed, f, J)):
            for i, wd in enumerate(host.words((s1 << 64) | s0, 4)):
                if last.get(i) != wd:
                    p.w(host.A_STG_V + i, wd)
                    last[i] = wd
            p.w(host.A_CMD, (host.OP_VX_CFG << 28) | (host.VX_RL << 24) | jx)
    host.dma_setup(p, *RING)
    xw = []
    for x in x0_slots(job):
        xw += host.words(host.pack(x + [0] * (g.N - len(x)), g.CB), g.nxw)
    p.arm_vx_ensemble(used, g.rec_words, mode, job.tl.GN, len(job.nbr), job.nbar, ntraj, seed, firsts, g.nxw, xw)
    p.w(host.A_RUN, 0)
    p.poll(host.A_IDLE, used, used)
    p.w(host.A_DMA_CTL, 0)
    return p


def pieces(words_of, ops: list[str], cap: int) -> list[list[int]]:
    """A program's ops as job programs of at most cap words each (split between ops; lanes keep their state
    from one job to the next). words_of: net.encode."""
    out, cur, n = [], [], 0
    for op in ops:
        w = words_of([op])
        if n + len(w) > cap and cur:
            out.append(cur)
            cur, n = [], 0
        cur += w
        n += len(w)
    if cur:
        out.append(cur)
    return out


def reference(job, cfg, ntraj: int, seed: int, first: int) -> list[list[list]]:
    """voxel.py's records of one lane's trajectories first .. first + ntraj - 1: [trajectory][slot] ->
    records (GRID and FINAL), with the board's streams: the slots' seeded for the first trajectory and carried
    on after (LOAD_SLOT keeping the RNG), the jobs' carried on too."""
    from ssa_model.xoroshiro import Stream
    hs = hopping(job)
    H = len(hs)
    jobs = [D.Rng(*s) for s in job_states(seed, first, njobs(job))]
    ns = len(job.species)
    dr = [[jobs[v * H + hs.index(i)] if i in hs else D.Rng(1, 2) for i in range(ns)] for v in range(K)]
    x0 = x0_slots(job)
    nbr = job.nbr + [[] for _ in range(K - len(job.nbr))]
    streams = [Stream(*s) for s in slot_states(seed, first)]
    out = []
    for n in range(ntraj):
        out.append(VX.simulate(job.cm, cfg, job.tl, job.barriers[-1], x0, streams, job.nbar,
                               nbr, job.hop, job.leave, job.split, dr, kinds=job.kinds, div_masks=job.div_masks,
                               jobs=jobs, thin_t=job.thin))
    return out
