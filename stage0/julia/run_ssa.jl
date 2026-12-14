# Stage-0 CPU baseline: exact SSA ensembles with Catalyst / JumpProcesses (docs/design_space.md §7).
#
# Problem setup mirrors the Catalyst PLOS Comp. Biol. 2023 benchmark (catalyst_make_benchmark.jl):
#   loadrxnetwork(BNGNetwork(), file); integer u0; save_positions=(false,false); SSAStepper().
#   (The 2023 code built DiscreteProblem + JumpProblem(rn, dprob, agg); Catalyst 17 takes the
#   aggregator as a keyword of JumpProblem(rn, u0, tspan) instead.)
#   solve with SSAStepper().
# Added here: an ensemble over EnsembleThreads() (run julia with -t N), and event counting.
#
# Usage:
#   julia --project=stage0/julia -t N stage0/julia/run_ssa.jl MODEL.net METHOD T_END N_TRAJ MODE [SEED]
#     METHOD: Direct | SortingDirect | RSSA | RSSACR | NRM | DirectCR
#     MODE:   time   - timed ensemble without counting, between @@ENERGY_START / @@ENERGY_STOP markers
#             count  - same ensemble with a no-op callback counting every jump (slower; gives "events")
#
# The jumps fired are a property of the model and T, not of the exact method, so "time" runs take their
# event count from a "count" run of the same model and T (stage0/results/event_counts.json), scaled by
# the number of trajectories. The count's standard error is reported with it.
#
# Last stdout line: one JSON object (read by stage0/energy.py).
using Catalyst, JumpProcesses, ReactionNetworkImporters, JSON3, Random, Statistics

const AGGS = Dict("Direct" => Direct, "SortingDirect" => SortingDirect, "RSSA" => RSSA, "RSSACR" => RSSACR,
                  "NRM" => NRM, "DirectCR" => DirectCR)
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const COUNTS = joinpath(ROOT, "stage0", "results", "event_counts.json")

function build(netfile, method)
    # ReactionNetworkImporters >= 1.5 returns the ReactionSystem itself, with u0 and p as its defaults.
    rn = complete(loadrxnetwork(BNGNetwork(), netfile))
    jprob = JumpProblem(rn, [], (0.0, 0.0); aggregator = AGGS[method](), save_positions = (false, false))
    jprob = remake(jprob; u0 = Int64.(jprob.prob.u0))     # integer state, as in the published benchmark
    return rn, jprob
end

function run_ensemble(jprob, T, ntraj, seed; count::Bool)
    jp = remake(jprob; tspan = (0.0, T))
    nfired = zeros(Int64, ntraj)
    finals = Vector{Vector{Int64}}(undef, ntraj)
    next = Threads.Atomic{Int}(1)
    # One task per thread. Each owns a deep copy of the problem (the aggregator state is mutable, so
    # a JumpProblem must not be shared between threads) and pulls trajectory indices dynamically.
    tasks = map(1:Threads.nthreads()) do _
        Threads.@spawn begin
            p = deepcopy(jp)
            cnt = Ref(0)
            cb = count ? DiscreteCallback((u, t, integ) -> (cnt[] += 1; false), integ -> nothing;
                                          save_positions = (false, false)) : nothing
            while (i = Threads.atomic_add!(next, 1)) <= ntraj
                rng = Xoshiro(hash((seed, i)))     # per-trajectory stream: reproducible under any threading
                cnt[] = 0
                sol = count ? solve(p, SSAStepper(); rng = rng, callback = cb) : solve(p, SSAStepper(); rng = rng)
                finals[i] = Int64.(sol.u[end])
                count && (nfired[i] = cnt[])
            end
        end
    end
    foreach(wait, tasks)
    return nfired, finals
end

function main(args)
    netfile, method, T, ntraj, mode = args[1], args[2], parse(Float64, args[3]), parse(Int, args[4]), args[5]
    seed = length(args) >= 6 ? parse(Int, args[6]) : 1
    model = splitext(basename(netfile))[1]
    count = mode == "count"

    t_load = @elapsed (rn, jprob) = build(netfile, method)
    # warm-up: compile solve and the ensemble path on a very short run
    t_warm = @elapsed run_ensemble(jprob, T * 1e-4, min(ntraj, 2 * Threads.nthreads()), seed + 10^6; count = count)
    GC.gc()

    println("@@ENERGY_START"); flush(stdout)
    t_sim = @elapsed (nfired, finals) = run_ensemble(jprob, T, ntraj, seed; count = count)
    println("@@ENERGY_STOP"); flush(stdout)

    rep = Dict{String, Any}("engine" => "julia_jumpprocesses", "method" => method, "mode" => mode, "model" => model,
                            "species" => length(species(rn)), "reactions" => length(reactions(rn)),
                            "t_end" => T, "trajectories" => ntraj, "threads" => Threads.nthreads(), "seed" => seed,
                            "load_s" => t_load, "warmup_s" => t_warm, "sim_wall_s" => t_sim,
                            "julia" => string(VERSION))
    key = "$(model)|$(T)"
    if count
        ev = sum(nfired)
        rep["events"] = ev
        rep["events_per_traj_mean"] = mean(nfired)
        rep["events_per_traj_sem"] = ntraj > 1 ? std(nfired) / sqrt(ntraj) : NaN
        rep["events_min"], rep["events_max"] = extrema(nfired)
        # record events per trajectory for later "time" runs
        db = Dict{String, Any}()
        isfile(COUNTS) && for (k, v) in pairs(JSON3.read(read(COUNTS, String)))
            db[string(k)] = v
        end
        # keep the count from the largest run of this model and T (the count does not depend on the method)
        if !haskey(db, key) || db[key][:trajectories] <= ntraj
            db[key] = Dict("mean" => mean(nfired), "sem" => rep["events_per_traj_sem"], "trajectories" => ntraj,
                           "method" => method)
        end
        mkpath(dirname(COUNTS))
        write(COUNTS, JSON3.write(db))
    else
        db = isfile(COUNTS) ? JSON3.read(read(COUNTS, String)) : nothing
        if db !== nothing && haskey(db, Symbol(key))
            e = db[Symbol(key)]
            rep["events"] = e[:mean] * ntraj
            rep["events_source"] = "count run: $(e[:trajectories]) trajectories, $(e[:method]), rel. s.e. $(e[:sem] / e[:mean])"
        else
            rep["events_source"] = "none: run MODE=count for $(key) first"
        end
    end
    ns = min(length(finals[1]), 64)
    M = reduce(hcat, finals)[1:ns, :]
    rep["mean"] = vec(mean(M; dims = 2))
    rep["var"] = ntraj > 1 ? vec(var(M; dims = 2)) : zeros(ns)
    rep["negative_counts"] = count_neg = sum(M .< 0)
    haskey(rep, "events") && (rep["events_per_s"] = rep["events"] / t_sim)
    println(JSON3.write(rep))
    return count_neg == 0 ? 0 : 1
end

exit(main(ARGS))
