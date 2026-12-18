# A persistent JumpProcesses worker for the supervisor's jump_cpu engine (ssafpga/engines.py).
#
# Loading Catalyst and compiling a model's jump problem takes tens of seconds, so the supervisor starts
# this once per session and sends it jobs. Problem setup follows stage0/julia/run_ssa.jl (the Catalyst
# PLOS Comp. Biol. 2023 benchmark): loadrxnetwork(BNGNetwork()), integer state, SSAStepper().
#
#   julia --project=stage0/julia -t N ssafpga/jump_server.jl
#
# Protocol: one JSON object per line on stdin; one reply per request on stdout, as a line starting with
# "@@" followed by JSON (anything else on stdout is ignored by the reader).
#   {"op": "prepare", "net": PATH, "method": "RSSACR", "T": t}    builds and compiles the problem, and
#      makes one copy of it per thread for end time T (T may be null)
#   {"op": "run", "net": PATH, "method": M, "T": t, "n": k, "seed": s, "batches": B, "threads": h,
#    "deadline_s": d (or null)}
#    optional "times": [t1, ..., T] (an output grid): the moments are then of the state at every grid
#    time, grid-time major (values g * species + i), from saveat
#      -> {"ok": true, "n": k, "mom_b": [{n, mean, M2, M3, M4} per batch], "sim_wall_s": ...}
#         trajectory i (1-based) goes to batch (i - 1) mod B; at most h tasks run (h <= julia's threads);
#         past the deadline no new trajectory starts and the reply is {"ok": false, "timeout": true}.
#   {"op": "prepare_ir", "ir": PATH, "T": t} and {"op": "run_ir", "ir": PATH, ...as run...}: the same for a model
#      given as the model IR v2's JSON (compiler/ir.py ModelIR.to_json; growth, division, rate laws, events,
#      draws, observables: jump_ir.jl); values per grid time are the species, then the observables
#   {"op": "quit"}
using Catalyst, JumpProcesses, ReactionNetworkImporters, JSON3, Random
const add_tstop! = JumpProcesses.DiffEqBase.add_tstop!
const DiscreteCallback = JumpProcesses.DiffEqBase.DiscreteCallback
include(joinpath(@__DIR__, "jump_ir.jl"))
const IRMODELS = Dict{String, Any}()
const IRCOPIES = Dict{Tuple{String, Float64}, Vector{Any}}()

irmodel(path) = get!(IRMODELS, path) do
    load_ir(JSON3.read(read(path, String); allow_inf = true))   # Python writes Infinity, NaN
end
# one problem per thread, each built afresh: Coevolve wraps the rate closures in FunctionWrappers (raw
# pointers), which deepcopy does not follow (an access violation, 2026-12-18)
ircopies(path, T) = get!(IRCOPIES, (path, T)) do
    m = irmodel(path)
    fetch.([Threads.@spawn ir_jump_problem(m, T) for _ in 1:Threads.nthreads()])
end

function run_ir(req)
    path = String(req.ir)
    m = irmodel(path)
    T = Float64(req.T)
    ps = ircopies(path, T)
    n, seed, B = Int(req.n), Int(req.seed), Int(req.batches)
    h = clamp(Int(req.threads), 1, Threads.nthreads())
    stop = req.deadline_s === nothing ? Inf : time() + Float64(req.deadline_s)
    grid = hasproperty(req, :times) && req.times !== nothing ? Float64.(collect(req.times)) : [T]
    K = m.N + length(m.obs)
    X = zeros(Float64, K * length(grid), n)
    next = Threads.Atomic{Int}(1)
    late = Threads.Atomic{Bool}(false)
    evs = Threads.Atomic{Int}(0)
    t = @elapsed begin
        tasks = map(1:h) do k
            Threads.@spawn begin
                jp = ps[k]
                while (i = Threads.atomic_add!(next, 1)) <= n
                    if time() > stop
                        late[] = true
                        break
                    end
                    rec, ne = ir_trajectory!(m, jp, grid, hash((seed, i)))
                    X[:, i] .= rec
                    Threads.atomic_add!(evs, ne)
                end
            end
        end
        foreach(wait, tasks)
    end
    late[] && return Dict("ok" => false, "timeout" => true)
    mom_b = [moments(X[:, b:B:n]) for b in 1:min(B, n)]
    Dict("ok" => true, "n" => n, "mom_b" => mom_b, "sim_wall_s" => t, "tasks" => h, "model_events" => evs[])
end

const AGGS = Dict("Direct" => Direct, "SortingDirect" => SortingDirect, "RSSA" => RSSA, "RSSACR" => RSSACR,
                  "NRM" => NRM, "DirectCR" => DirectCR)
const PROBS = Dict{Tuple{String, String}, Any}()
# one copy of the problem per thread and end time: the aggregator state is mutable, and deep-copying a
# network of 10^4 reactions per call costs more than a short call's simulation
const COPIES = Dict{Tuple{String, String, Float64}, Vector{Any}}()

copies(net, method, T) = get!(COPIES, (net, method, T)) do
    jp = remake(problem(net, method); tspan = (0.0, T))
    # each copy is made inside its own task, so it lives in that thread's allocation pools: copies made
    # by one thread share cache lines and ran 1.7x slower (multistate, measured 2026-12-16)
    fetch.([Threads.@spawn deepcopy(jp) for _ in 1:Threads.nthreads()])
end

function problem(net, method)
    get!(PROBS, (net, method)) do
        rn = complete(loadrxnetwork(BNGNetwork(), net))
        jp = JumpProblem(rn, [], (0.0, 0.0); aggregator = AGGS[method](), save_positions = (false, false))
        jp = remake(jp; u0 = Int64.(jp.prob.u0))
        # compile solve on a very short run
        solve(remake(jp; tspan = (0.0, 1e-9)), SSAStepper(); rng = Xoshiro(1))
        jp
    end
end

function moments(X::Matrix{Float64})            # species x trajectories -> central sums
    n = size(X, 2)
    mu = vec(sum(X; dims = 2)) ./ n
    D = X .- mu
    D2 = D .* D
    Dict("n" => n, "mean" => mu, "M2" => vec(sum(D2; dims = 2)), "M3" => vec(sum(D2 .* D; dims = 2)),
         "M4" => vec(sum(D2 .* D2; dims = 2)))
end

function run(req)
    ps = copies(String(req.net), String(req.method), Float64(req.T))
    n, seed, B = Int(req.n), Int(req.seed), Int(req.batches)
    h = clamp(Int(req.threads), 1, Threads.nthreads())
    stop = req.deadline_s === nothing ? Inf : time() + Float64(req.deadline_s)
    ns = length(ps[1].prob.u0)
    grid = hasproperty(req, :times) && req.times !== nothing ? Float64.(collect(req.times)) : Float64[]
    G = max(length(grid), 1)
    X = zeros(Float64, ns * G, n)
    next = Threads.Atomic{Int}(1)
    late = Threads.Atomic{Bool}(false)
    t = @elapsed begin
        tasks = map(1:h) do k
            Threads.@spawn begin
                p = ps[k]
                while (i = Threads.atomic_add!(next, 1)) <= n
                    if time() > stop
                        late[] = true
                        break
                    end
                    if isempty(grid)
                        sol = solve(p, SSAStepper(); rng = Xoshiro(hash((seed, i))))
                        X[:, i] .= sol.u[end]
                    else
                        sol = solve(p, SSAStepper(); rng = Xoshiro(hash((seed, i))), saveat = grid)
                        for (g, tg) in enumerate(grid)
                            q = findfirst(tt -> abs(tt - tg) <= 1e-12 * max(1.0, abs(tg)), sol.t)
                            q === nothing && error("no saved state at t = $tg")
                            X[(g - 1) * ns + 1:g * ns, i] .= sol.u[q]
                        end
                    end
                end
            end
        end
        foreach(wait, tasks)
    end
    late[] && return Dict("ok" => false, "timeout" => true)
    mom_b = [moments(X[:, b:B:n]) for b in 1:min(B, n)]
    Dict("ok" => true, "n" => n, "mom_b" => mom_b, "sim_wall_s" => t, "tasks" => h)
end

function reply(d)
    println("@@", JSON3.write(d))
    flush(stdout)
end

reply(Dict("ok" => true, "ready" => true, "threads" => Threads.nthreads(), "julia" => string(VERSION)))
for line in eachline(stdin)
    isempty(strip(line)) && continue
    req = JSON3.read(line)
    try
        if req.op == "quit"
            reply(Dict("ok" => true))
            break
        elseif req.op == "prepare"
            t = @elapsed begin
                problem(String(req.net), String(req.method))
                # compile the ensemble and moments path too, on a very short run; then the copies for T
                JSON3.write(run((net = req.net, method = req.method, T = 1e-9, n = 2 * Threads.nthreads(),
                                 seed = 0, batches = 2, threads = Threads.nthreads(), deadline_s = nothing)))
                req.T === nothing || copies(String(req.net), String(req.method), Float64(req.T))
            end
            reply(Dict("ok" => true, "prepare_s" => t))
        elseif req.op == "run"
            reply(run(req))
        elseif req.op == "prepare_ir"
            t = @elapsed begin
                path = String(req.ir)
                delete!(IRMODELS, path)                      # the file may have been rewritten
                for k in [k for k in keys(IRCOPIES) if k[1] == path]
                    delete!(IRCOPIES, k)
                end
                T = Float64(req.T)
                JSON3.write(run_ir((ir = req.ir, T = T, n = 2 * Threads.nthreads(), seed = 0, batches = 2,
                                    threads = Threads.nthreads(), deadline_s = nothing, times = nothing)))
            end
            reply(Dict("ok" => true, "prepare_s" => t))
        elseif req.op == "run_ir"
            reply(run_ir(req))
        else
            reply(Dict("ok" => false, "error" => "unknown op $(req.op)"))
        end
    catch e
        reply(Dict("ok" => false, "error" => sprint(showerror, e)))
    end
end
