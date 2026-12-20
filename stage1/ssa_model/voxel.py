"""Voxel-slot lane (docs/voxel_lane.md §4): one trajectory of a lattice on one lane, slot = voxel.

Every slot runs the voxel's reactions in timeline mode (lane_a.tl_slot). Each window flagged to pause
ends at a step boundary. When every slot has paused (a barrier), the diffusion unit runs integer
half steps (diffuse.half_step) on all counts, and every slot resumes with its new counts. Strang
splitting D(h/2) R(h) D(h/2): one half step at the first and the last barrier, two at the others.

Timeline used by stage2/rtl/voxel_lane.sv: window 0 has length 0 and pauses (the first barrier is at
t = 0), window 1 has length h, pauses and wraps to itself (WRAP0 = 1); T_end is a multiple of h, so the
last barrier is at T_end and every slot ends right after it (its FINAL record carries the diffused
counts). nbar = T_end / h + 1 barriers.
"""
from __future__ import annotations

from . import diffuse as D
from .lane_a import FINAL, GRID, NEVER, PAUSE, CompiledModel, LaneConfig, Timeline, tl_slot
from .xoroshiro import Stream


def timeline(model: CompiledModel, h_int: int, G0: int = NEVER, DG: int = 0, GN: int = 0) -> Timeline:
    C, ce = list(model.C), list(model.ce)
    return Timeline([C, C], [ce, ce], [0, h_int], [True, True], [False, True], G0, DG, GN, WRAP0=1)


def simulate(model: CompiledModel, cfg: LaneConfig, tl: Timeline, T_end: float, x0: list[list[int]],
             streams: list[tuple[int, int]], nbar: int, nbr, hop: list[bool], leave, split,
             drngs: list[list[D.Rng]], cnt: dict | None = None, kinds: dict | None = None,
             div_masks: list | None = None, jobs: list | None = None, thin_t: dict | None = None,
             banks: dict | None = None, extra_leave=()) -> list[list]:
    """Records (GRID and FINAL) per slot; drngs[v][i] (the diffusion streams) are advanced in place.

    Barrier kinds (growth and division, ssafpga/lane_vx.py): kinds[w] = (nh, div) for the barrier at the end of
    window w: nh half steps (None: the rule above, 1 at the first and the last barrier, else 2), then, if div,
    one thin pass (diffuse.thin) per species list in div_masks, drawing from jobs (the unit's RNG memory by job
    index; jobs[v H + r] must be drngs[v][hs[r]] for the diffusion's H hopping species hs). Windows not in
    kinds: (None, False). For refined jobs, banks[w] selects a leave map for each half step.
    Bank zero is leave and banks 1..L are extra_leave[0..L-1]."""
    leave_maps = [leave, *extra_leave]
    V = len(x0)
    # a slot's stream: a seed (s0, s1), or a Stream that carries on (LOAD_SLOT keeping the RNG)
    gens = [tl_slot(model, cfg, tl, streams[v] if isinstance(streams[v], Stream) else Stream(*streams[v]), T_end, x0[v])
            for v in range(V)]
    recs: list[list] = [[] for _ in range(V)]
    pend = [next(g) for g in gens]
    for b in range(nbar):
        # run every slot to its pause
        x = []
        for v in range(V):
            while pend[v].kind == GRID:
                recs[v].append(pend[v])
                pend[v] = next(gens[v])
            if pend[v].kind != PAUSE:
                raise ValueError(f"slot {v} reached {pend[v].kind} before barrier {b}")
            x.append(list(pend[v].x))
        ws = {pend[v].k for v in range(V)}
        if len(ws) != 1:
            raise ValueError(f"slots paused at different windows {sorted(ws)} at barrier {b}")
        w = ws.pop()
        nh, div = (kinds or {}).get(w, (None, False))
        for i in range((1 if b in (0, nbar - 1) else 2) if nh is None else nh):
            bank = banks[w][i] if banks is not None else 0
            D.half_step(x, drngs, nbr, hop, leave_maps[bank], split, cnt)
        if div:
            for sp in div_masks:
                D.thin(x, jobs, sp, thin_t, cnt)
        pend = [gens[v].send(x[v]) for v in range(V)]
    for v in range(V):
        while True:
            r = pend[v]
            if r.kind == PAUSE:
                raise ValueError(f"slot {v} paused after the last barrier")
            recs[v].append(r)
            if r.kind == FINAL:
                break
            pend[v] = next(gens[v])
    return recs
