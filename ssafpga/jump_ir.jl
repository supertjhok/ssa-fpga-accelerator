# The model IR v2 (compiler/ir.py) on JumpProcesses, for jump_server.jl (docs/work_plan.md W3).
#
# Everything the C engine study/hybrid.c runs exactly, built without Catalyst from the IR's JSON:
# - reactions are ConstantRateJumps; one whose propensity reads t or a varying volume is a bounded
#   VariableRateJump (urate/lrate from interval arithmetic over [t, t + L], L = the time for a 1 %
#   volume change or T/100 for laws that read t), run exactly by the Coevolve aggregator (thinning);
# - volumes: constant, exponential or linear laws per compartment; division at the deterministic time V
#   reaches `at` (binomial partition of the compartment's species except the kept ones, V -> reset);
# - time events, divisions and output-grid times are tstops; state events are checked after every
#   step (a DiscreteCallback), fire on false -> true, cascade, and re-arm at once if the assignments
#   made the trigger false; a trigger that reads t or a varying volume gets its next crossing (for the
#   current state) as a tstop, found by interval subdivision to 1e-13 relative;
# - event assignments may draw random numbers (SBML distrib, compiler/ir.py DISTS); species no
#   reaction reads or changes keep real values, others are rounded;
# - the state and the observables are recorded at every grid time (events at a grid time first).
# Interval arithmetic and the draws follow study/hybrid.c (ieval, draw_dist); the C code is the spec.

using Random

const OPNAMES = ["n", "c", "p", "V", "t", "+", "-", "*", "/", "^", "neg", "exp", "log", "sin", "cos", "tan", "tanh",
                 "abs", "floor", "ceil", "not", "<", "<=", ">", ">=", "==", "!=", "and", "or", "pw", "draw"]
const OPIDX = Dict(n => i for (i, n) in enumerate(OPNAMES))
const DISTS = ["normal", "uniform", "exponential", "gamma", "poisson", "cauchy", "chisquare", "rayleigh",
               "bernoulli", "laplace", "lognormal", "binomial"]
const ARITY = [2, 2, 1, 2, 1, 2, 1, 1, 1, 2, 2, 2]
const DV_MAX = 0.01
const TWIN = 0.01

struct Op
    op::Int
    i::Int
    v::Float64
end

struct Comp
    size::Float64
    kind::Int          # 0 constant, 1 exponential, 2 linear
    rate::Float64
    at::Float64        # 0: no division
    reset::Float64
end

struct Rx
    isprog::Bool
    c::Float64
    pat::Vector{Tuple{Int, Int}}                  # (species, k)
    scl::Vector{Tuple{Int, Int, Float64}}         # (0 volume / 1 parameter, index, exponent)
    prog::Vector{Op}
    net::Vector{Tuple{Int, Int}}
    readst::Bool
    readsV::Vector{Int}                           # varying compartments it reads
end

struct Ev
    kind::Int          # 0 time, 1 state
    t::Float64
    trig::Vector{Op}
    init::Bool
    cont::Bool         # reads t or a varying volume
    asg::Vector{Tuple{Int, Int, Vector{Op}}}      # (0 species / 1 parameter, index, program)
end

struct IRModel
    N::Int
    x0::Vector{Float64}
    sc::Vector{Int}
    kept::Vector{Bool}
    free::Vector{Bool}
    comps::Vector{Comp}
    P0::Vector{Float64}
    rx::Vector{Rx}
    ev::Vector{Ev}
    tev::Vector{Int}   # time events, by time
    sev::Vector{Int}
    obs::Vector{Vector{Op}}
end

mutable struct IRState
    P::Vector{Float64}
    birth::Vector{Float64}
    nextdiv::Vector{Float64}
    V::Vector{Float64}
    vl::Vector{Float64}
    vh::Vector{Float64}
    st::Vector{Float64}
    sl::Vector{Float64}
    sh::Vector{Float64}
    evp::Vector{Bool}
    rng::Xoshiro
    grid::Vector{Float64}
    gi::Int
    ti::Int
    rec::Vector{Float64}       # (N + observables) x grid, grid-time major
    T::Float64
    events::Int
end

# ---- loading ----
function compile_prog(code, pid, cid)
    ops = Op[]
    for o in code
        name = String(o[1])
        op = OPIDX[name]
        if name == "n"
            push!(ops, Op(op, Int(o[2]) + 1, 0.0))
        elseif name == "c"
            v = o[2] === nothing ? NaN : Float64(o[2])
            push!(ops, Op(op, 0, v))
        elseif name == "p"
            push!(ops, Op(op, pid[String(o[2])], 0.0))
        elseif name == "V"
            push!(ops, Op(op, cid[String(o[2])], 0.0))
        elseif name in ("and", "or", "pw")
            push!(ops, Op(op, Int(o[2]), 0.0))
        elseif name == "draw"
            push!(ops, Op(op, (findfirst(==(String(o[2])), DISTS) - 1) * 8 + Int(o[3]), 0.0))
        else
            push!(ops, Op(op, 0, 0.0))
        end
    end
    ops
end

function load_ir(d)
    species = [String(s) for s in d.species]
    N = length(species)
    comps_j = d.compartments
    cid = Dict(String(c.id) => k for (k, c) in enumerate(comps_j))
    pnames = [String(k) for k in keys(d.parameters)]
    pid = Dict(k => i for (i, k) in enumerate(pnames))
    P0 = Float64[d.parameters[Symbol(k)] === nothing ? NaN : Float64(d.parameters[Symbol(k)]) for k in pnames]
    kinds = Dict("constant" => 0, "exponential" => 1, "linear" => 2)
    comps = Comp[]
    kept = falses(N)
    for c in comps_j
        k = kinds[String(c.law.kind)]
        dv = c.division
        push!(comps, Comp(Float64(c.size), k, Float64(c.law.rate), dv === nothing ? 0.0 : Float64(dv.at),
                          dv === nothing ? 0.0 : Float64(dv.reset)))
        if dv !== nothing
            for i in dv.keep
                kept[Int(i) + 1] = true
            end
        end
    end
    sc = [cid[String(s)] for s in (isempty(d.species_compartment) ? fill(comps_j[1].id, N) : d.species_compartment)]
    varying = Set(k for (k, c) in enumerate(comps) if c.kind != 0)
    rx = Rx[]
    used = falses(N)
    for r in d.reactions
        p = r.prop
        net = [(parse(Int, String(k)) + 1, Int(v)) for (k, v) in pairs(r.net) if Int(v) != 0]
        for (i, _) in net
            used[i] = true
        end
        if String(p.form) == "mass_action"
            pat = [(parse(Int, String(k)) + 1, Int(v)) for (k, v) in pairs(p.pattern)]
            scl = Tuple{Int, Int, Float64}[]
            for (key, e) in pairs(p.scales)
                kind, id = split(String(key), ":"; limit = 2)
                push!(scl, kind == "V" ? (0, cid[id], Float64(e)) : (1, pid[id], Float64(e)))
            end
            for (i, _) in pat
                used[i] = true
            end
            rv = [k for (kind, k, _) in scl if kind == 0 && k in varying]
            push!(rx, Rx(false, Float64(p.c), pat, scl, Op[], net, false, rv))
        else
            prog = compile_prog(p.code, pid, cid)
            for o in prog
                o.op == OPIDX["n"] && (used[o.i] = true)
            end
            rt = any(o.op == OPIDX["t"] for o in prog)
            rv = unique([o.i for o in prog if o.op == OPIDX["V"] && o.i in varying])
            push!(rx, Rx(true, 0.0, Tuple{Int, Int}[], Tuple{Int, Int, Float64}[], prog, net, rt, rv))
        end
    end
    ev = Ev[]
    for e in d.events
        asg = Tuple{Int, Int, Vector{Op}}[]
        for a in e.assignments
            tg = String(a.target)
            tg == "compartment" && error("event $(e.id) assigns a compartment")
            push!(asg, tg == "species" ? (0, parse(Int, String(a.id)) + 1, compile_prog(a.code, pid, cid)) :
                                         (1, pid[String(a.id)], compile_prog(a.code, pid, cid)))
        end
        if haskey(e.trigger, :time)
            push!(ev, Ev(0, Float64(e.trigger.time), Op[], Bool(e.initial_value), false, asg))
        else
            trig = compile_prog(e.trigger.state, pid, cid)
            cont = any(o.op == OPIDX["t"] || (o.op == OPIDX["V"] && o.i in varying) for o in trig)
            push!(ev, Ev(1, 0.0, trig, Bool(e.initial_value), cont, asg))
        end
    end
    tev = sort([k for (k, e) in enumerate(ev) if e.kind == 0]; by = k -> ev[k].t)
    sev = [k for (k, e) in enumerate(ev) if e.kind == 1]
    obs = [compile_prog(o.code, pid, cid) for o in d.observables]
    IRModel(N, Float64.(collect(d.x0)), sc, collect(kept), [!u for u in used], comps, P0, rx, ev, tev, sev, obs)
end

# ---- volumes ----
@inline function vol(m::IRModel, p::IRState, c::Int, t::Float64)
    q = m.comps[c]
    q.kind == 1 ? q.size * exp(q.rate * (t - p.birth[c])) : q.kind == 2 ? q.size + q.rate * (t - p.birth[c]) : q.size
end
@inline tau_c(q::Comp, v) = q.kind == 1 ? log(v / q.size) / q.rate : (v - q.size) / q.rate
function set_vols!(m, p, t)
    for c in eachindex(m.comps)
        p.V[c] = vol(m, p, c, t)
    end
end
function set_range!(m, p, a, b)
    for c in eachindex(m.comps)
        v1, v2 = vol(m, p, c, a), vol(m, p, c, b)
        p.vl[c] = min(v1, v2)
        p.vh[c] = max(v1, v2)
    end
end

# ---- random draws (study/hybrid.c draw_dist) ----
function gamma_d(g, k)
    k < 1 && return gamma_d(g, k + 1) * rand(g)^(1 / k)
    d = k - 1 / 3
    c = 1 / sqrt(9d)
    while true
        z = randn(g)
        v = 1 + c * z
        v <= 0 && continue
        v = v^3
        u = rand(g)
        (u < 1 - 0.0331 * z^4 || log(u) < 0.5 * z^2 + d * (1 - v + log(v))) && return d * v
    end
end
function binom_d(g, n, p)
    k = 0.0
    n = floor(n + 0.5)
    while n > 64
        a = 1 + floor(n / 2)
        b = n + 1 - a
        ga = gamma_d(g, a)
        X = ga / (ga + gamma_d(g, b))
        if X >= p
            n = a - 1
            p = p / X
        else
            k += a
            n = b - 1
            p = (p - X) / (1 - X)
        end
    end
    for _ in 1:Int(n)
        k += rand(g) < p
    end
    k
end
function pois_d(g, mu)
    k = 0.0
    while mu > 16
        m = floor(7mu / 8)
        X = gamma_d(g, m)
        if X < mu
            k += m
            mu -= X
        else
            return k + binom_d(g, m - 1, mu / X)
        end
    end
    L, q, j = exp(-mu), 1.0, -1
    while true
        j += 1
        q *= rand(g)
        q > L || break
    end
    k + j
end
function draw_dist(g, kind, a)
    n = length(a)
    k = ARITY[kind + 1]
    lo, hi = -Inf, Inf
    if n == 1 && k == 2 && (kind == 5 || kind == 9)
        q1, q2 = 0.0, a[1]
    elseif n == k
        q1, q2 = a[1], k > 1 ? a[2] : 0.0
    elseif n == k + 2
        q1, q2 = a[1], k > 1 ? a[2] : 0.0
        lo, hi = a[k + 1], a[k + 2]
    else
        return NaN
    end
    for _ in 1:10_000_000
        v = kind == 0 ? q1 + q2 * randn(g) :
            kind == 1 ? q1 + (q2 - q1) * rand(g) :
            kind == 2 ? -log(rand(g)) / q1 :
            kind == 3 ? q2 * gamma_d(g, q1) :
            kind == 4 ? pois_d(g, q1) :
            kind == 5 ? q1 + q2 * tan(pi * (rand(g) - 0.5)) :
            kind == 6 ? 2 * gamma_d(g, q1 / 2) :
            kind == 7 ? q1 * sqrt(-2 * log(rand(g))) :
            kind == 8 ? Float64(rand(g) < q1) :
            kind == 9 ? (u = rand(g) - 0.5; q1 - q2 * sign(u) * log(1 - 2abs(u))) :
            kind == 10 ? exp(q1 + q2 * randn(g)) : binom_d(g, q1, q2)
        lo <= v <= hi && return v
    end
    NaN
end

# ---- point and interval evaluation (study/hybrid.c peval, ieval) ----
function peval(code::Vector{Op}, x, t, V, P, s, rng)
    sp = 0
    @inbounds for o in code
        op = o.op
        if op == 1
            sp += 1; s[sp] = x[o.i]
        elseif op == 2
            sp += 1; s[sp] = o.v
        elseif op == 3
            sp += 1; s[sp] = P[o.i]
        elseif op == 4
            sp += 1; s[sp] = V[o.i]
        elseif op == 5
            sp += 1; s[sp] = t
        elseif 6 <= op <= 10 || 22 <= op <= 27
            b = s[sp]; sp -= 1; a = s[sp]
            s[sp] = op == 6 ? a + b : op == 7 ? a - b : op == 8 ? a * b : op == 9 ? a / b : op == 10 ? a^b :
                    op == 22 ? Float64(a < b) : op == 23 ? Float64(a <= b) : op == 24 ? Float64(a > b) :
                    op == 25 ? Float64(a >= b) : op == 26 ? Float64(a == b) : Float64(a != b)
        elseif 11 <= op <= 21
            a = s[sp]
            s[sp] = op == 11 ? -a : op == 12 ? exp(a) : op == 13 ? (a > 0 ? log(a) : a == 0 ? -Inf : NaN) :
                    op == 14 ? sin(a) : op == 15 ? cos(a) : op == 16 ? tan(a) : op == 17 ? tanh(a) :
                    op == 18 ? abs(a) : op == 19 ? floor(a) : op == 20 ? ceil(a) : Float64(a == 0)
        elseif op == 28 || op == 29
            n = o.i
            r = op == 28
            for q in sp-n+1:sp
                v = s[q] != 0
                r = op == 28 ? (r && v) : (r || v)
            end
            sp -= n - 1; s[sp] = r
        elseif op == 30
            n = o.i
            base = sp - (2n + 1) + 1
            out = s[sp]
            for q in 0:n-1
                if s[base + 2q + 1] != 0
                    out = s[base + 2q]
                    break
                end
            end
            sp = base; s[sp] = out
        else   # draw
            n = o.i % 8
            v = rng === nothing ? NaN : draw_dist(rng, o.i ÷ 8, s[sp-n+1:sp])
            sp -= n - 1; s[sp] = v
        end
    end
    s[1]
end

@inline zmul(a, b) = (a == 0 || b == 0) ? 0.0 : a * b
function imul(al, ah, bl, bh)
    p1, p2, p3, p4 = zmul(al, bl), zmul(al, bh), zmul(ah, bl), zmul(ah, bh)
    min(p1, p2, p3, p4), max(p1, p2, p3, p4)
end
function ipow(al, ah, p)
    if al >= 0
        p >= 0 && return ((al == 0 && p == 0) ? 1.0 : al^p), ah^p
        return (ah > 0 ? ah^p : Inf), (al > 0 ? al^p : Inf)
    end
    if p == floor(p)
        (p < 0 && ah >= 0) && return -Inf, Inf
        a, b = al^p, ah^p
        l, h = min(a, b), max(a, b)
        ah >= 0 && return min(l, 0.0), max(h, 0.0)
        return l, h
    end
    -Inf, Inf
end
function isin(l, h)
    (!isfinite(l) || !isfinite(h) || h - l >= 2pi) && return -1.0, 1.0
    a, b = sin(l), sin(h)
    lo, hi = min(a, b), max(a, b)
    pi / 2 + 2pi * ceil((l - pi / 2) / 2pi) <= h && (hi = 1.0)
    -pi / 2 + 2pi * ceil((l + pi / 2) / 2pi) <= h && (lo = -1.0)
    lo, hi
end
@inline itrue(l, h) = l > 0 || h < 0
@inline ifalse(l, h) = l == 0 && h == 0
@inline tri(t, f) = t ? (1.0, 1.0) : f ? (0.0, 0.0) : (0.0, 1.0)

function ieval(code::Vector{Op}, xl, xh, vl, vh, P, tl, th, sl, sh)
    sp = 0
    @inbounds for o in code
        op = o.op
        if op == 1
            sp += 1; sl[sp] = xl[o.i]; sh[sp] = xh[o.i]
        elseif op == 2
            sp += 1; v = isnan(o.v) ? 0.0 : o.v; sl[sp] = v; sh[sp] = v
        elseif op == 3
            sp += 1; sl[sp] = sh[sp] = P[o.i]
        elseif op == 4
            sp += 1; sl[sp] = vl[o.i]; sh[sp] = vh[o.i]
        elseif op == 5
            sp += 1; sl[sp] = tl; sh[sp] = th
        elseif op == 31
            sp -= o.i % 8 - 1; sl[sp] = -Inf; sh[sp] = Inf
        elseif 11 <= op <= 21
            l, h = sl[sp], sh[sp]
            if op == 11
                l, h = -h, -l
            elseif op == 12
                l, h = exp(min(l, 700.0)), h < 700 ? exp(h) : Inf
            elseif op == 13
                l, h = l > 0 ? log(l) : -Inf, h > 0 ? log(h) : -Inf
            elseif op == 14
                l, h = isin(l, h)
            elseif op == 15
                l, h = isin(l + pi / 2, h + pi / 2)
            elseif op == 16
                l, h = -Inf, Inf
                (isfinite(sl[sp]) && isfinite(sh[sp]) && floor((sl[sp] + pi / 2) / pi) == floor((sh[sp] + pi / 2) / pi)) &&
                    ((l, h) = (tan(sl[sp]), tan(sh[sp])))
            elseif op == 17
                l, h = tanh(l), tanh(h)
            elseif op == 18
                l, h = l >= 0 ? (l, h) : h <= 0 ? (-h, -l) : (0.0, max(-l, h))
            elseif op == 19
                l, h = floor(l), floor(h)
            elseif op == 20
                l, h = ceil(l), ceil(h)
            else
                l, h = tri(ifalse(l, h), itrue(l, h))
            end
            sl[sp], sh[sp] = l, h
        elseif 6 <= op <= 10 || 22 <= op <= 27
            bl, bh = sl[sp], sh[sp]; sp -= 1; al, ah = sl[sp], sh[sp]
            if op == 6
                l, h = al + bl, ah + bh
            elseif op == 7
                l, h = al - bh, ah - bl
            elseif op == 8
                l, h = imul(al, ah, bl, bh)
            elseif op == 9
                l, h = (bl > 0 || bh < 0) ? imul(al, ah, min(1 / bl, 1 / bh), max(1 / bl, 1 / bh)) : (-Inf, Inf)
            elseif op == 10
                if bl == bh
                    l, h = ipow(al, ah, bl)
                elseif al > 0
                    c = (al^bl, al^bh, ah^bl, ah^bh)
                    l, h = minimum(c), maximum(c)
                else
                    l, h = -Inf, Inf
                end
            elseif op == 22
                l, h = tri(ah < bl, al >= bh)
            elseif op == 23
                l, h = tri(ah <= bl, al > bh)
            elseif op == 24
                l, h = tri(al > bh, ah <= bl)
            elseif op == 25
                l, h = tri(al >= bh, ah < bl)
            elseif op == 26
                l, h = tri(al == ah == bl == bh, ah < bl || bh < al)
            else
                l, h = tri(ah < bl || bh < al, al == ah == bl == bh)
            end
            sl[sp], sh[sp] = l, h
        elseif op == 28 || op == 29
            n = o.i
            alltrue = all(itrue(sl[q], sh[q]) for q in sp-n+1:sp)
            anyfalse = any(ifalse(sl[q], sh[q]) for q in sp-n+1:sp)
            anytrue = any(itrue(sl[q], sh[q]) for q in sp-n+1:sp)
            allfalse = all(ifalse(sl[q], sh[q]) for q in sp-n+1:sp)
            sp -= n - 1
            sl[sp], sh[sp] = op == 28 ? tri(alltrue, anyfalse) : tri(anytrue, allfalse)
        else   # pw: the hull of the branches that may be taken
            n = o.i
            base = sp - (2n + 1) + 1
            l, h = Inf, -Inf
            done = false
            for q in 0:n-1
                cl, ch = sl[base + 2q + 1], sh[base + 2q + 1]
                ifalse(cl, ch) && continue
                l, h = min(l, sl[base + 2q]), max(h, sh[base + 2q])
                if itrue(cl, ch)
                    done = true
                    break
                end
            end
            if !done
                l, h = min(l, sl[sp]), max(h, sh[sp])
            end
            sp = base; sl[sp], sh[sp] = l, h
        end
    end
    sl[1], sh[1]
end

# ---- propensities and bounds ----
@inline function cnt(n, k)
    k == 1 && return n
    n < k && return 0.0
    a = 1.0
    for r in 0:k-1
        a *= (n - r) / (r + 1)
    end
    a
end
function prop(m::IRModel, r::Rx, u, p::IRState, t)
    if !isempty(r.readsV) || r.readst
        set_vols!(m, p, t)
    end
    if r.isprog
        a = peval(r.prog, u, t, p.V, p.P, p.st, nothing)
        return (a > 0) ? a : 0.0
    end
    a = r.c
    for (i, k) in r.pat
        a *= cnt(u[i], k)
        a == 0 && return 0.0
    end
    for (kind, k, e) in r.scl
        a *= (kind == 0 ? (m.comps[k].kind == 0 ? m.comps[k].size : p.V[k]) : p.P[k])^e
    end
    a
end
function rinterval(m::IRModel, r::Rx, u, p::IRState, t)
    L = r.readst ? TWIN * p.T : Inf
    for c in r.readsV
        q = m.comps[c]
        L = min(L, q.kind == 1 ? log1p(DV_MAX) / abs(q.rate) : DV_MAX * vol(m, p, c, t) / abs(q.rate))
    end
    L
end
function pbound(m::IRModel, r::Rx, u, p::IRState, t, upper::Bool)
    L = rinterval(m, r, u, p, t)
    set_range!(m, p, t, t + L)
    if r.isprog
        l, h = ieval(r.prog, u, u, p.vl, p.vh, p.P, t, t + L, p.sl, p.sh)
        upper && !isfinite(h) && error("propensity unbounded over a window")
        return upper ? max(h, 0.0) : max(l, 0.0)
    end
    a = r.c
    for (i, k) in r.pat
        a *= cnt(u[i], k)
    end
    a == 0 && return 0.0
    for (kind, k, e) in r.scl
        if kind == 1
            a *= p.P[k]^e
        else
            f1, f2 = p.vl[k]^e, p.vh[k]^e
            a *= upper ? max(f1, f2) : min(f1, f2)
        end
    end
    a
end

# ---- events ----
function fire!(m::IRModel, e::Ev, u, p::IRState, t)
    p.events += 1
    set_vols!(m, p, t)
    vals = [peval(c, u, t, p.V, p.P, p.st, p.rng) for (_, _, c) in e.asg]
    for ((tg, i, _), v) in zip(e.asg, vals)
        if tg == 0
            u[i] = m.free[i] ? v : max(0.0, floor(v + 0.5))
        else
            p.P[i] = v
        end
    end
end
function check_state!(m::IRModel, u, p::IRState, t)
    any_ = false
    for _ in 1:1000
        fired = false
        set_vols!(m, p, t)
        for k in m.sev
            e = m.ev[k]
            cur = peval(e.trig, u, t, p.V, p.P, p.st, nothing) != 0
            if cur && !p.evp[k]
                fire!(m, e, u, p, t)
                fired = any_ = true
                set_vols!(m, p, t)
                cur = peval(e.trig, u, t, p.V, p.P, p.st, nothing) != 0
            end
            p.evp[k] = cur
        end
        fired || break
    end
    any_
end
function first_change(m::IRModel, code, cur::Bool, a, b, u, p::IRState)
    stack = [(a, b)]
    budget = 4000
    while !isempty(stack) && budget > 0
        budget -= 1
        lo, hi = pop!(stack)
        set_range!(m, p, lo, hi)
        l, h = ieval(code, u, u, p.vl, p.vh, p.P, lo, hi, p.sl, p.sh)
        (cur ? itrue(l, h) : ifalse(l, h)) && continue
        if hi - lo <= 1e-13 * max(1.0, abs(hi))
            set_vols!(m, p, hi)
            (peval(code, u, hi, p.V, p.P, p.st, nothing) != 0) != cur && return hi
            continue
        end
        mid = 0.5 * (lo + hi)
        push!(stack, (mid, hi))
        push!(stack, (lo, mid))
    end
    if budget == 0
        set_vols!(m, p, b)
        (peval(code, u, b, p.V, p.P, p.st, nothing) != 0) != cur && return b
    end
    Inf
end
function next_crossing(m::IRModel, u, p::IRState, t)
    best = Inf
    for k in m.sev
        e = m.ev[k]
        e.cont || continue
        tx = first_change(m, e.trig, p.evp[k], t, min(p.T, best), u, p)
        best = min(best, tx)
    end
    best
end
function divide!(m::IRModel, c::Int, u, p::IRState, t)
    for i in 1:m.N
        (m.sc[i] == c && !m.kept[i]) || continue
        n = Int(floor(u[i] + 0.5))
        u[i] = n > 0 ? binom_d(p.rng, n, 0.5) : 0.0
    end
    q = m.comps[c]
    p.birth[c] = t - tau_c(q, q.reset)
    p.nextdiv[c] = p.birth[c] + tau_c(q, q.at)
end
function record!(m::IRModel, u, p::IRState, g::Int, t)
    K = m.N + length(m.obs)
    off = (g - 1) * K
    for i in 1:m.N
        p.rec[off + i] = u[i]
    end
    if !isempty(m.obs)
        set_vols!(m, p, t)
        for (q, c) in enumerate(m.obs)
            p.rec[off + m.N + q] = peval(c, u, t, p.V, p.P, p.st, nothing)
        end
    end
end

# the one callback: divisions and time events at t, state events, grid records, the next crossing
function step_affect!(m::IRModel, integ)
    p, u, t = integ.p, integ.u, integ.t
    tiny = 1e-12 * max(1.0, abs(t))
    changed = false
    for c in eachindex(m.comps)
        if m.comps[c].at > 0 && t >= p.nextdiv[c] - tiny && t < p.T
            divide!(m, c, u, p, t)
            p.nextdiv[c] < p.T && add_tstop!(integ, p.nextdiv[c])
            changed = true
        end
    end
    while p.ti <= length(m.tev) && m.ev[m.tev[p.ti]].t <= t + tiny && t < p.T
        fire!(m, m.ev[m.tev[p.ti]], u, p, t)
        p.ti += 1
        changed = true
    end
    if !isempty(m.sev)
        changed |= check_state!(m, u, p, t)
    end
    G = length(p.grid)
    while p.gi < G && p.grid[p.gi] <= t + tiny
        record!(m, u, p, p.gi, t)
        p.gi += 1
    end
    if any(m.ev[k].cont for k in m.sev)
        tx = next_crossing(m, u, p, t)
        tx < p.T && add_tstop!(integ, tx)
    end
    changed && reset_aggregated_jumps!(integ)
    nothing
end

function ir_jump_problem(m::IRModel, T::Float64)
    nk = length(m.obs)
    S = 2 + maximum(length, vcat([r.prog for r in m.rx], [e.trig for e in m.ev], [c for e in m.ev for (_, _, c) in e.asg],
                                 m.obs, [Op[]]))
    p = IRState(copy(m.P0), zeros(length(m.comps)), fill(Inf, length(m.comps)), [c.size for c in m.comps],
                zeros(length(m.comps)), zeros(length(m.comps)), zeros(S), zeros(S), zeros(S),
                falses(length(m.ev)) |> collect, Xoshiro(0), [T], 1, 1, zeros(m.N + nk), T, 0)
    # Plain mass action (no program, no parameter scale, volume scales only of constant compartments) goes into
    # one MassActionJump: hundreds of ConstantRateJumps (a lattice) take minutes to compile, one MassActionJump
    # none (W6). JumpProcesses orders mass-action jumps, then constant-rate, then variable-rate ones; the
    # dependency graph uses that order.
    isvar = [r.readst || !isempty(r.readsV) for r in m.rx]
    isma = [!r.isprog && !isvar[j] && all(s[1] == 0 && m.comps[s[2]].kind == 0 for s in r.scl) for (j, r) in enumerate(m.rx)]
    order = vcat(findall(isma), findall(j -> !isma[j] && !isvar[j], eachindex(m.rx)), findall(isvar))   # position -> reaction
    pos = invperm(order)                                     # reaction -> position
    jumps = Any[]
    mas = findall(isma)
    if !isempty(mas)
        rates = [m.rx[j].c * prod((m.comps[s[2]].size^s[3] for s in m.rx[j].scl); init = 1.0) for j in mas]
        rst = [isempty(m.rx[j].pat) ? [0 => 1] : [i => k for (i, k) in m.rx[j].pat] for j in mas]
        nst = [[i => d for (i, d) in m.rx[j].net] for j in mas]
        push!(jumps, MassActionJump(rates, rst, nst; scale_rates = true))
    end
    for j in order
        isma[j] && continue
        r = m.rx[j]
        aff = let net = r.net
            integ -> (for (i, d) in net; integ.u[i] += d; end)
        end
        rate = let r = r
            (u, p, t) -> prop(m, r, u, p, t)
        end
        if isvar[j]
            ur = let r = r
                (u, p, t) -> pbound(m, r, u, p, t, true)
            end
            lr = let r = r
                (u, p, t) -> pbound(m, r, u, p, t, false)
            end
            ri = let r = r
                (u, p, t) -> rinterval(m, r, u, p, t)
            end
            push!(jumps, VariableRateJump(rate, aff; urate = ur, lrate = lr, rateinterval = ri))
        else
            push!(jumps, ConstantRateJump(rate, aff))
        end
    end
    # dependency graph (positions): a jump's rate reads the species another changes; every jump depends on itself
    reads = [r.isprog ? Set(o.i for o in r.prog if o.op == 1) : Set(i for (i, _) in r.pat) for r in m.rx]
    readers = Dict{Int, Vector{Int}}()
    for k in eachindex(m.rx), i in reads[k]
        push!(get!(readers, i, Int[]), pos[k])
    end
    dg = Vector{Vector{Int}}(undef, length(m.rx))
    for j in eachindex(m.rx)
        dg[pos[j]] = sort(unique(vcat([pos[j]], [q for (i, _) in m.rx[j].net for q in get(readers, i, Int[])])))
    end
    dprob = DiscreteProblem(copy(m.x0), (0.0, T), p)
    if isempty(jumps)   # no reactions: a jump that never fires keeps the aggregator happy
        push!(jumps, ConstantRateJump((u, p, t) -> 0.0, integ -> nothing))
        dg = [[1]]
    end
    JumpProblem(dprob, Coevolve(), jumps...; dep_graph = dg, save_positions = (false, false))
end

# one trajectory: the record (values x grid, grid-time major) and the number of model events
function ir_trajectory!(m::IRModel, jp, grid::Vector{Float64}, rng_seed)
    p = jp.prob.p
    T = jp.prob.tspan[2]
    p.P .= m.P0
    p.birth .= 0
    for (c, q) in enumerate(m.comps)
        p.nextdiv[c] = q.at > 0 ? tau_c(q, q.at) : Inf
    end
    p.rng = Xoshiro(hash((rng_seed, 0x5eed)))
    p.grid = grid
    p.gi = 1
    p.ti = 1
    p.T = T
    p.events = 0
    K = m.N + length(m.obs)
    length(p.rec) == K * length(grid) || (p.rec = zeros(K * length(grid)))
    u0 = copy(m.x0)
    for k in m.sev
        p.evp[k] = m.ev[k].init
    end
    check_state!(m, u0, p, 0.0)
    while p.gi < length(grid) && grid[p.gi] <= 0
        record!(m, u0, p, p.gi, 0.0)
        p.gi += 1
    end
    tst = Float64[]
    append!(tst, [g for g in grid if 0 < g < T])
    append!(tst, [m.ev[k].t for k in m.tev if 0 < m.ev[k].t < T])
    append!(tst, [x for x in p.nextdiv if x < T])
    if any(m.ev[k].cont for k in m.sev)
        tx = next_crossing(m, u0, p, 0.0)
        tx < T && push!(tst, tx)
    end
    cb = DiscreteCallback((u, t, integ) -> true, integ -> step_affect!(m, integ); save_positions = (false, false))
    jp.prob.u0 .= u0                      # copied at init (alias_u0 false)
    sol = solve(jp, SSAStepper(); rng = Xoshiro(rng_seed), callback = cb, tstops = sort!(tst),
                save_start = false, save_end = true)
    u = copy(sol.u[end])
    while p.ti <= length(m.tev) && m.ev[m.tev[p.ti]].t <= T
        fire!(m, m.ev[m.tev[p.ti]], u, p, T)
        p.ti += 1
    end
    while p.gi <= length(grid)
        record!(m, u, p, p.gi, T)
        p.gi += 1
    end
    p.rec, p.events
end
