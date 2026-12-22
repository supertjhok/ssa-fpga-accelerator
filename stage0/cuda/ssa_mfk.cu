// Persistent adaptive conditional MFK / SSA worker for small mass-action systems.
// One thread per independent trajectory. See docs/cuda_mfk.md.
#include <curand_kernel.h>
#include <algorithm>
#include <fstream>
#include <iostream>
#include <vector>
#include "../../include/ssa_moments.h"

using U64 = unsigned long long;
using RNG = curandStatePhilox4_32_10_t;
constexpr int NS = 16, NR = 32, NT = 128, LIMIT = 100000000;
struct Reaction {
    double c;
    int i, j, dst, delta[NS];  // absent input = -1, dst = -2 for slow-only
};
struct Model {
    int n, m, nt, initial[NS];
    Reaction r[NR];
    double times[NT];
};
__constant__ Model model;
struct Stats {
    int steps, mixed, events, changes, maximum, halves, exact, error;
    U64 jumps;
};

__device__ double uniform_open(RNG &rng) {
    return (curand(&rng) + .5) * 0x1p-32;
}

// Integer rejection sampler. A flat central box and two geometric tails
// dominate the PMF divided by its modal value by log-concavity.
// n < 0 selects Poisson(parameter), otherwise Binomial(n, parameter).
__device__ int sample(RNG &rng, int n, double parameter) {
    bool poisson = n < 0, reflect = !poisson && parameter > .5;
    double p = reflect ? 1. - parameter : parameter;
    if (p == 0 || n == 0) return reflect ? n : 0;
    if (!(p > 0 && p <= LIMIT)) return -1;
    int mode = int(poisson ? p : (n + 1.) * p);
    int width = int(ceil(2 * sqrt(poisson ? p : n * p * (1 - p))));
    int lo = max(0, mode - width), hi = poisson ? mode + width : min(n, mode + width);
    double odds = poisson ? p : p / (1. - p);
    double ql = lo ? lo / (poisson ? odds : (n - lo + 1.) * odds) : 0.;
    double qr = (poisson ? odds : (n - hi) * odds) / (hi + 1.);
    double left = ql / (1 - ql), right = qr / (1 - qr);
    double box = hi - lo + 1.;
    for (int attempt = 0; attempt < 256; ++attempt) {
        double u = uniform_open(rng) * (box + left + right);
        int k;
        double envelope = 0;
        if (u < box) k = lo + int(u);
        else {
            bool lower = u < box + left;
            double logq = log(lower ? ql : qr);
            int d = 1 + int(log(uniform_open(rng)) / logq);
            k = lower ? lo - d : hi + d;
            if (k < 0 || (!poisson && k > n)) continue;
            envelope = d * logq;
        }
        double f = (k - mode) * log(odds) + lgamma(mode + 1.) - lgamma(k + 1.);
        if (!poisson) f += lgamma(n - mode + 1.) - lgamma(n - k + 1.);
        if (log(uniform_open(rng)) <= f - envelope) return reflect ? n - k : k;
    }
    return -1;
}

__device__ double hazard(const Reaction &r, const int *x) {
    if (r.i < 0) return r.c;
    if (r.j < 0) return r.c * x[r.i];
    if (r.i == r.j) return r.c * (.5 * x[r.i] * (x[r.i] - 1));
    return r.c * x[r.i] * x[r.j];
}

__device__ bool apply(const Reaction &r, int *x, int count) {
    if (count < 0 || count > LIMIT) return false;
    for (int i = 0; i < model.n; ++i) {
        long long y = x[i] + (long long)count * r.delta[i];
        if (y < 0 || y > LIMIT) return false;
        x[i] = int(y);
    }
    return true;
}

__device__ double ssa(RNG &rng, int *x, double h, unsigned skip, int limit, Stats &s) {
    double t = 0;
    while (t < h && limit-- > 0) {
        double total = 0;
        for (int a = 0; a < model.m; ++a)
            if (!(skip & (1u << a))) total += hazard(model.r[a], x);
        if (total == 0) return h;
        double next = t - log(uniform_open(rng)) / total;
        if (next >= h) return h;
        if (!(next > t) || ++s.events > 1000000) return -1;
        t = next;
        double choice = uniform_open(rng) * total, sum = 0;
        int a = 0;
        for (; a < model.m; ++a) {
            if (skip & (1u << a)) continue;
            sum += hazard(model.r[a], x);
            if (sum > choice) break;
        }
        if (a == model.m || !apply(model.r[a], x, 1)) return -1;
    }
    return t;
}

__device__ double probability(const Reaction &r, double h) {
    return r.i < 0 ? h * r.c : -expm1(-h * r.c);
}

// For independent jumps J, E[X'] = x + S E[J], Cov[X'] = S Var[J] S^T.
// Compute just the entries needed by each slow propensity.
__device__ bool acceptable(const int *x, unsigned fast, double h) {
    for (int a = 0; a < model.m; ++a) {
        const Reaction &r = model.r[a];
        if ((fast & (1u << a)) || r.i < 0) continue;
        double mi = x[r.i], mj = r.j < 0 ? 0 : x[r.j], cov = 0;
        for (unsigned bits = fast; bits; bits &= bits - 1) {
            const Reaction &f = model.r[__ffs(bits) - 1];
            double p = probability(f, h);
            double mean = f.i < 0 ? p : p * x[f.i];
            double var = f.i < 0 ? p : mean * (1. - p);
            mi += f.delta[r.i] * mean;
            if (r.j >= 0) {
                mj += f.delta[r.j] * mean;
                cov += f.delta[r.i] * f.delta[r.j] * var;
            }
        }
        double pair = mi * mj + cov;
        double predicted = r.c * (r.j < 0 ? mi : r.i == r.j ? .5 * (pair - mi) : pair);
        double current = hazard(r, x);
        if (!(fabs(predicted - current) * h <= .1 * (1 + current * h))) return false;
    }
    return true;
}

__device__ bool trajectory(RNG &rng, int *out, Stats &s) {
    int x[NS];
    for (int i = 0; i < model.n; ++i) x[i] = model.initial[i];
    double t = 0;
    unsigned previous = 0;
    for (int g = 0; g < model.nt; ++g) {
        double target = model.times[g];
        while (t < target) {
            if (s.steps + s.exact >= 100000) return false;
            double remaining = target - t, rate = 0, loss = 0;
            unsigned fast = 0, sources = 0, destinations = 0;
            for (int a = 0; a < model.m; ++a) {
                const Reaction &r = model.r[a];
                if (r.dst == -2) continue;
                double pool = r.i < 0 ? r.c * remaining : x[r.i];
                double prop = hazard(r, x);
                if (pool < 64 || prop * remaining < 4) continue;
                // Competing exits and chains stay slow. Shared sinks are fine.
                unsigned src = r.i < 0 ? 0 : 1u << r.i;
                unsigned dst = r.dst < 0 ? 0 : 1u << r.dst;
                if ((src & (sources | destinations)) || (dst & sources)) continue;
                sources |= src;
                destinations |= dst;
                fast |= 1u << a;
                rate += prop;
                if (src) loss = fmax(loss, r.c);
            }
            bool mixed = __popc(fast) < model.m;
            double h = mixed && loss > 0 ? fmin(remaining, .2 / loss) : remaining;
            bool ok = false;
            for (int k = 0; k < 20 && fast && rate * h >= 1; ++k) {
                if (!mixed || acceptable(x, fast, h)) { ok = true; break; }
                h *= .5;
                ++s.halves;
            }
            if (!ok) {
                fast = 0;
                h = ssa(rng, x, remaining, 0, 8, s);
                ++s.exact;
            } else {
                if (mixed && ssa(rng, x, h / 2, fast, INT_MAX, s) < 0) return false;
                for (unsigned bits = fast; bits; bits &= bits - 1) {
                    const Reaction &f = model.r[__ffs(bits) - 1];
                    int z = sample(rng, f.i < 0 ? -1 : x[f.i], probability(f, h));
                    if (!apply(f, x, z)) return false;
                    s.jumps += z;
                }
                if (mixed && ssa(rng, x, h / 2, fast, INT_MAX, s) < 0) return false;
                s.mixed += mixed;
                s.maximum = max(s.maximum, __popc(fast));
                ++s.steps;
            }
            if (s.steps + s.exact > 1 && previous != fast) ++s.changes;
            previous = fast;
            if (!(t + h > t)) return false;
            t = h == remaining ? target : t + h;
        }
        for (int i = 0; i < model.n; ++i) *out++ = x[i];
    }
    return true;
}

__global__ void simulate(int count, U64 seed, U64 first, int *out, Stats *stats) {
    int id = blockIdx.x * blockDim.x + threadIdx.x;
    if (id >= count) return;
    RNG rng;
    curand_init(seed ^ (1ULL << 63), first + id, 0, &rng);
    Stats s = {};
    s.error = !trajectory(rng, out + id * model.n * model.nt, s);
    stats[id] = s;
}

#define CUDA(call) do { cudaError_t err = (call); if (err != cudaSuccess) { \
    fprintf(stderr, "%s\n", cudaGetErrorString(err)); return 1; } } while (0)

int main(int argc, char **argv) {
    if (argc < 2) return 1;
    std::ifstream in(argv[1]);
    Model m = {};
    if (!(in >> m.n >> m.m >> m.nt) || m.n < 1 || m.n > NS || m.m < 1 ||
        m.m > NR || m.nt < 1 || m.nt > NT) return 1;
    for (int i = 0; i < m.n; ++i)
        if (!(in >> m.initial[i]) || m.initial[i] < 0 || m.initial[i] > LIMIT) return 1;
    for (int g = 0; g < m.nt; ++g)
        if (!(in >> m.times[g]) || !std::isfinite(m.times[g]) || m.times[g] < (g ? m.times[g-1] : 0)) return 1;
    for (int a = 0; a < m.m; ++a) {
        Reaction &r = m.r[a];
        if (!(in >> r.c >> r.i >> r.j >> r.dst) || !std::isfinite(r.c) || !(r.c > 0) ||
            r.i < -1 || r.i >= m.n || r.j < -1 || r.j >= m.n || r.dst < -2 || r.dst >= m.n) return 1;
        for (int i = 0; i < m.n; ++i) if (!(in >> r.delta[i])) return 1;
    }
    in.close();
    CUDA(cudaMemcpyToSymbol(model, &m, sizeof(m)));
    int k = m.n * m.nt, capacity = std::min(65536, 4194304 / k);
    int *out;
    Stats *stats;
    CUDA(cudaMalloc(&out, capacity * k * sizeof(int)));
    CUDA(cudaMalloc(&stats, capacity * sizeof(Stats)));
    std::vector<int> values(capacity * k);
    std::vector<Stats> rows(capacity);
    puts("@@SSA_MFK_WORKER 1");
    fflush(stdout);
    int n;
    U64 seed, first;
    while (std::cin >> n >> seed >> first && n > 0) {
        int groups = std::min(n, mom_batches());
        std::vector<Mom> moments(groups * k);
        U64 steps=0, mixed=0, events=0, changes=0, halves=0, exact=0, jumps=0;
        int maximum = 0;
        for (int offset = 0; offset < n;) {
            int batch = std::min(capacity, n - offset);
            simulate<<<(batch + 127)/128, 128>>>(batch, seed, first + offset, out, stats);
            CUDA(cudaGetLastError());
            CUDA(cudaMemcpy(rows.data(), stats, batch * sizeof(Stats), cudaMemcpyDeviceToHost));
            CUDA(cudaMemcpy(values.data(), out, batch * k * sizeof(int), cudaMemcpyDeviceToHost));
            for (int j = 0; j < batch; ++j) {
                const Stats &s = rows[j];
                if (s.error) {
                    fprintf(stderr, "MFK trajectory %llu exceeded numerical or work limits\n", first + offset + j);
                    return 2;
                }
                steps += s.steps; mixed += s.mixed; events += s.events; jumps += s.jumps;
                changes += s.changes; halves += s.halves; exact += s.exact;
                maximum = std::max(maximum, s.maximum);
                Mom *group = moments.data() + ((offset + j) % groups) * k;
                for (int i = 0; i < k; ++i) mom_add(group + i, values[j*k+i]);
            }
            offset += batch;
        }
        printf("{\"mode\":\"mfk_ssa\",\"seed\":%llu,\"first\":%llu,\"trajectories\":%d,"
               "\"grid\":%d,\"values\":%d,\"mfk_steps\":%llu,\"mixed_steps\":%llu,"
               "\"ssa_events\":%llu,\"repartitions\":%llu,\"max_fast_channels\":%d,"
               "\"step_halvings\":%llu,\"ssa_only_windows\":%llu,\"represented_events\":%llu",
               seed, first, n, m.nt, m.n, steps, mixed, events, changes, maximum, halves, exact, events + jumps);
        mom_print_b(stdout, moments.data(), k, groups);
        puts("}");
        fflush(stdout);
    }
    cudaFree(out);
    cudaFree(stats);
    return 0;
}
