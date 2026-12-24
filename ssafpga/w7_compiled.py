"""Content-addressed W7 envelope programs and interval descriptors."""
from functools import lru_cache
import hashlib
import json
import os
from pathlib import Path
import struct

from . import ddr_cache, images
from .w7_thinning import _assemble
from .w7_volume import Schedule, Volume


@lru_cache(maxsize=1)
def _compiler():
    h = hashlib.sha256(b"W7-compiled-1")
    for name in ("w7_compiled","w7_envelope","w7_thinning","w7_volume","w7_activity","w7"):
        h.update(Path(__file__).with_name(name+".py").read_bytes())
    h.update((Path(__file__).resolve().parents[1]/"stage1/ssa_model/funcunit.py").read_bytes())
    return h.digest()


def location(cache,variant,nw,horizon,capacity,bounds,laws):
    if cache is None:
        cache = variant in images.COMPILED_IMAGES
    if cache is False or os.getenv("SSA_MODEL_CACHE")=="off":
        return None
    folder = ddr_cache.directory() if cache is True else Path(cache)
    try:
        h = hashlib.sha256(_compiler())
        h.update(ddr_cache.key(nw,horizon,capacity).encode())
        h.update(json.dumps([images.W7_SERVERS[variant],bounds],allow_nan=False).encode())
        # A byte per original reaction, plus a short table of unique laws.
        classes = bytearray(len(nw.reactions))
        groups = {}
        for j in sorted(laws):
            law = laws[j]
            if not isinstance(law[0],Volume):
                return None
            classes[j] = groups.setdefault(law,len(groups)+1)
        h.update(json.dumps([(v.kind,v.fold,p) for v,p in groups],allow_nan=False).encode())
        h.update(classes)
        return folder/"envelopes"/(h.hexdigest()+".bin")
    except (OSError,ValueError,TypeError,OverflowError):
        # Let the normal compiler validate unsupported/scalar input types.
        return None


def save(path,base):
    p = base.program
    p.cache_key = path.stem
    extra = dict(policy=p.policy,shift=base.shift,classes=base.classes.hex(),table=base.table,
                 groups=[(v.fold,v.kind,power) for v,power in base.groups])
    try:
        ddr_cache.save(p,path=path,extra=extra)
        p.cache_status = "miss"
    except OSError:
        p.cache_status = "unavailable"


def load(path,variant):
    try:
        p,d = ddr_cache.read_program(path,path.stem,variant,restore_policy=True)
        groups = tuple((Volume(f,k),power) for f,k,power in d["groups"])
        classes = bytes.fromhex(d["classes"])
        shift,table = d["shift"],d["table"]
        if (not 1<=len(groups)<=3 or len(classes)!=len(p.order) or max(classes)>len(groups)
                or len(table)!=512*len(groups) or not 0<=shift<=35 or p.lane.end!=1<<(shift+28)
                or any(type(x) is not int or not 0<=x<2**32 for x in table)):
            return None
        return _assemble(p,shift,classes,table,groups)
    except (OSError,ValueError,KeyError,TypeError,AttributeError,struct.error,IndexError,OverflowError):
        return None


def schedule(path,base,steps,compile_schedule):
    """Store only seed-independent scale factors and affine tables."""
    if path is None or steps==1:
        return compile_schedule(base,steps)
    count = len(base.groups)
    width = 1+513*count
    key = hashlib.sha256(f"{path.stem}/{steps}".encode()).digest()
    target = path.with_suffix(f".{steps}.dat")
    try:
        if target.stat().st_size==32+4*steps*width:
            raw = target.read_bytes()
            if hashlib.sha256(key+raw[32:]).digest()==raw[:32]:
                rows = tuple(struct.iter_unpack(f"<{width}I",raw[32:]))
                if len(rows)==steps:
                    return Schedule(base.program,base.classes,tuple(r[:count] for r in rows),
                                    (base.program.lane.end//steps,)*steps,tuple(r[count:] for r in rows))
    except (OSError,struct.error):
        pass
    result = compile_schedule(base,steps)
    data = b"".join(struct.pack(f"<{width}I",*f,*t)
                    for f,t in zip(result.factors,result.tables,strict=True))
    try:
        ddr_cache.write(target,hashlib.sha256(key+data).digest()+data)
    except OSError:
        pass
    return result
