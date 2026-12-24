"""v35 ARM-managed ensembles over the existing W7 10G mailbox."""
from dataclasses import replace
from operator import index
from time import perf_counter

from . import ddr, images, net
from ssa_model.xoroshiro import stream_state

MAX_GROUPS = 256


def command(plan,seeds,slots,first):
    """One ordinary schedule, then four words per additional group."""
    template = plan.command(seeds[0],slots,first)
    room = 1+(net.PROG_MAX_W-3-len(template))//4
    count = min(room,len(seeds),MAX_GROUPS)
    if count < 2:
        return template,template,1
    words = [ddr.GROUPS,count,len(template),*template]
    for seed in seeds[1:count]:
        for x in stream_state(seed,first):
            words.extend(ddr.pair(x))
    return words,template,count


def decode(plan,seeds,slots,first,template,result,start,replay):
    """Accept only an intact prefix of complete groups, in request order."""
    if (not 0 < result.records <= slots*len(seeds) or result.records%slots
            or result.drain_s<=0 or result.flagged):
        raise net.NetError("invalid group count, flags or device time")
    out = result.out
    pos = ticks = events = 0
    rows = []
    for i in range(result.records//slots):
        if pos+5 > len(out):
            raise net.NetError("missing group header")
        size,lo,hi,t0,t1 = out[pos:pos+5]
        pos += 5
        work = lo | (hi<<32)
        dt = t0 | (t1<<32)
        if not dt or size<44 or pos+size>len(out):
            raise net.NetError("invalid group length or timing")
        frame = replace(result,records=slots,events=work,drain_s=dt/net.GT_HZ,
                        out=out[pos:pos+size],udp=result.udp if not i else dict(requests=0,retries=0))
        row,final = plan.decode(template,frame,seeds[i],slots,first,start,replay and not i)
        # Only the aggregate has measured wall and job time. Never invent
        # per-group timings or charge a single transfer multiple times.
        row.pop("wall_s")
        row.pop("job_s")
        row.update(submission=int(i==0),batch_index=i,batch_groups=result.records//slots)
        rows.append((row,final))
        events += work
        ticks += dt
        pos += size
    if pos!=len(out) or events!=result.events or abs(ticks-result.drain_s*net.GT_HZ)>.5:
        raise net.NetError("inconsistent ARM batch totals")
    rows[0][0].update(batch_wall_s=perf_counter()-start,batch_job_s=result.job_s)
    return rows


def _submit(link,plan,seeds,slots,first):
    start = perf_counter()
    words,template,count = command(plan,seeds,slots,first)
    if count==1:
        row,final = plan.run(link,seeds[0],slots,first)
        row.update(submission=1,batch_groups=1,batch_index=0)
        return [(row,final)]
    variant = plan.program.variant
    ddr.require_idle(link,variant)
    replay = False
    try:
        result = ddr.submit(link,words)
    except ddr.ThermalDrift:
        # Only this explicit discard authorizes replay. No earlier batch
        # or prefix is resubmitted on timeout or malformed output.
        ddr.temperature(link,recalibrate=True,variant=variant)
        ddr.require_idle(link,variant)
        replay = True
        result = ddr.submit(link,words)
    return decode(plan,seeds[:count],slots,first,template,result,start,replay)


def run(ensemble,link,seeds,slots,first,batch_size):
    seeds = [index(s) for s in seeds]
    slots,first,batch_size = map(index,(slots,first,batch_size))
    if not 1<=batch_size<=MAX_GROUPS or not 1<=slots<=16:
        raise ValueError("expected 1..256 groups and 1..16 slots")
    if not 0<=first<=2**64-slots or any(not 0<=s<2**64 for s in seeds):
        raise ValueError("expected unsigned 64-bit seeds and stream range")
    results = []
    while len(results)<len(seeds):
        pos = len(results)
        n,source = ensemble._select(slots)
        settled = ensemble._settled(slots,n,source)
        if (not settled or ensemble.program.variant not in images.GROUP_IMAGES
                or batch_size==1 or len(seeds)-pos==1):
            row,final = ensemble.run(link,seeds[pos],slots,first)
            row.update(submission=1,batch_index=0,batch_groups=1)
            results.append((row,final))
            continue
        rows = _submit(link,ensemble._plans[n],seeds[pos:pos+batch_size],slots,first)
        for row,final in rows:
            _,source = ensemble._select(slots)
            ensemble._observe(slots,n,source,row)
            results.append((row,final))
    return results
