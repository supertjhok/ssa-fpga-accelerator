"""W7 v33 time-dependent rejection sampling for prescribed volumes.

The FPGA evaluates the reciprocal of the acceptance fraction at every
candidate timestamp. The count envelope is the ordinary W7 bound with
the maximum rate coefficient over the requested time interval.
"""
from dataclasses import dataclass, replace
import math
from time import perf_counter

from . import ddr, images, net
from .w7_volume import Volume


def inverse_table(volume, power):
    """256 affine segments of max(rate)/rate, Q5.27 with signed slopes."""
    if not isinstance(volume, Volume) or not math.isfinite(power):
        raise ValueError("invalid thinning law")
    if abs(power * math.log2(volume.fold)) >= 5:
        raise ValueError("thinning requires a coefficient range below 32-fold")
    envelope = max(1.,volume.fold**power)
    values = []
    for i in range(257):
        t = i/256
        v = volume.fold**t if volume.kind=="exponential" else (1-t)+t*volume.fold
        ratio = round((1 << 27)*envelope/v**power)
        if not (1 << 27) <= ratio < (1 << 32):
            raise ValueError("thinning requires a coefficient range below 32-fold")
        values.append(ratio)
    words = []
    for base, tip in zip(values[:-1],values[1:],strict=True):
        if not -(1 << 31) <= tip-base < (1 << 31):
            raise ValueError("segment slope out of range")
        words.extend([base, (tip-base)&0xffffffff])
    return words


@dataclass(frozen=True)
class Thinning:
    program: ddr.Program
    shift: int
    classes: bytes
    table: tuple
    header: tuple
    groups: tuple = ()

    def command(self, seed, slots=16, first=0):
        p = self.program
        return [*self.header, *p.command(seed, slots, p.pins, first)]

    def reference(self, seed, slots=16, first=0):
        return self.program.lane.run(slots, seed, first=first, deferred=True, repair_profile=True,
                                     thinning=(self.shift, self.classes, self.table))

    def run(self, link, seed, slots=16, first=0):
        start = perf_counter()
        cmd = self.command(seed,slots,first)
        ddr.require_idle(link,self.program.variant)
        replay = False
        try:
            r = ddr.submit(link,cmd)
        except ddr.ThermalDrift:
            ddr.temperature(link,recalibrate=True,variant=self.program.variant)
            replay = True
            r = ddr.submit(link,cmd)
        return self.decode(cmd,r,seed,slots,first,start,replay)

    def decode(self,cmd,r,seed,slots,first,start,replay):
        row, final = ddr.decode(self.program,cmd[len(self.header):],r.out)
        if r.records != slots or r.events > row["candidates"] or r.drain_s <= 0:
            raise net.NetError("invalid thinning response")
        row.update(seed=seed, slots=slots, first=first, events=r.events, device_s=r.drain_s,
                   job_s=r.job_s, wall_s=perf_counter()-start, udp=r.udp, thermal_replay=replay)
        return row, final


def compile_model(model, horizon, laws=None, *, cache=False, bounds="auto", capacity=4096):
    """Compile explicit {original_index: (Volume, power)} laws or read the IR.

    Channels of order 0..3 may vary. Fixed channels may also be fourth order.
    """
    if laws is None:
        from .w7_volume import lower
        model, laws = lower(model, horizon)
    if not laws:
        raise ValueError("supply at least one varying rate")
    p = ddr.compile_model(model,horizon,capacity,images.W7_DDR_THIN,cache=cache,bounds=bounds)
    if not set(laws).issubset(p.positions):
        raise ValueError("unknown reaction index")
    # Choose a power-of-two internal horizon so every table covers the entire
    # physical time axis. Scale all coefficients by the inverse time dilation.
    shift = (p.lane.end-1).bit_length()-28
    if not 0 <= shift <= 35:
        raise ValueError("horizon outside thinning clock range")
    end = 1 << (shift+28)
    dilation = horizon*(1 << p.lane.ft)/end
    classes = bytearray(len(p.order))
    groups, table, rates = {}, [], {}
    for j,rx in enumerate(model.network.reactions):
        rate = rx.c*dilation
        if j in laws:
            law = laws[j]
            if rx.order() > 3:
                raise ValueError("a varying channel needs an unused fourth factor selector")
            if law not in groups:
                if len(groups) == 3:
                    raise ValueError("at most three distinct thinning laws")
                table.extend(inverse_table(*law))
                groups[law] = len(groups)+1
            classes[p.positions[j]] = groups[law]
            v,power = law
            rate *= max(1.,v.fold**power)
        if rate != rx.c:
            rates[j] = replace(rx,c=rate)
    p = p.reprice(rates,profile=dict(sparse=p.lane.sparse_bounds))
    p = replace(p,lane=replace(p.lane,end=end),rate_request=(),fixed_pins=(),
                profile=dict(sparse=p.lane.sparse_bounds))
    if p.upper_total > (1 << 64)-1:
        raise OverflowError("thinning bound sum overflow")
    return _assemble(p, shift, classes, table, groups)


def _assemble(p, shift, classes, table, groups):
    mapping = [0]*((len(classes)+15)//16)
    for j,g in enumerate(classes):
        mapping[j//16] |= g << (2*(j%16))
    header = (ddr.THIN,len(classes),len(groups),shift,*mapping,*table)
    return Thinning(p,shift,bytes(classes),tuple(table),header,tuple(groups))
