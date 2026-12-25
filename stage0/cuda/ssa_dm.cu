// Ensemble direct-method SSA on the GPU: the stage-0 GPU baseline (docs/design_space.md §7).
//
// One thread = one trajectory. Each thread keeps its counts and propensities in global memory, laid
// out [index][trajectory] so a warp's accesses coalesce. Per event:
//   1. a0 is kept incrementally (accumulator type ACC) and recomputed exactly every RESYNC events;
//   2. tau = -ln(u1)/a0; mu = first j with sum_{i<=j} a_i > u2*a0 (linear scan);
//   3. apply the net stoichiometry of mu; recompute the propensities of mu's dependents only.
// This is the usual GPU ensemble SSA (dependency graph + linear search). It suits small and medium
// networks; for large ones it is a weak baseline, which is the point of measuring it.
//
// With -DFIXED (ssa_dm_fx.exe, the build the supervisor uses) propensities are 64-bit integers in units of
// 2^-shift, so every sum is exact: nothing is absorbed, a0 does not drift and needs no resync, and mu is the
// reaction that holds a uniform integer below a0. Float sums (ssa_dm_f32.exe) lose the small propensities of a
// large network: on EGFR (3,749 reactions) 13 % of the possible reactions could never fire. The integer sums
// also keep exact block totals, so above BLOCK_MIN reactions the scan reads about 2 sqrt(M) values, not M. The host
// picks the shift; a trajectory that would pass 2^62 stops the run, which restarts with a smaller shift. Exit
// code 3: no shift holds both the total and the smallest rate constant to 2^-13; use ssa_dm.exe.
//
// Model input: the flat tables written by stage0/bngnet.py --flat (canonical binomial convention).
// Output: progress on stderr; the LAST stdout line is one JSON object with "events", "sim_wall_s",
// trajectory counts and per-species mean/variance at the end time (for checking against CPU runs).
//
// Build (Developer environment of VS 2022 Build Tools):
//   nvcc -O3 -arch=sm_89 -o ssa_dm.exe ssa_dm.cu          (-DACC=float: ssa_dm_f32.exe; -DFIXED: ssa_dm_fx.exe)
// Run:
//   ssa_dm.exe MODEL.flat T_END N_TRAJ [SEED] [EVENTS_PER_LAUNCH]
//
// RNG: cuRAND Philox4x32-10, one subsequence per trajectory (statistically independent streams).
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <vector>
#include <string>
#include <fstream>
#include <sstream>
#include <chrono>
#include <cuda_runtime.h>
#include <curand_kernel.h>
#include "../../include/ssa_moments.h"

#ifdef FIXED
#define ACC unsigned long long
#define PROP unsigned long long
#define LIMIT (1ULL << 62)
#ifndef BLOCK_MIN
#define BLOCK_MIN 64        // block totals for networks with more reactions than this
#endif
#endif
#ifndef ACC
#define ACC double          // accumulator for a0 and the selection scan; -DACC=float to compare
#endif
#ifndef PROP
#define PROP float          // stored propensity type
#endif
#define RESYNC 1024
#ifdef FIXED
#define TYPE_NAME(t) "uint64"
#else
#define TYPE_NAME(t) (sizeof(t) == 8 ? "double" : "float")
#endif

#define CK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { \
    fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(e_), __FILE__, __LINE__); exit(1);} } while (0)

struct Model {
    int N = 0, M = 0;
    std::vector<int> x0;
    std::vector<double> c;
    std::vector<int> nr, rs0, rn0, rs1, rn1;          // up to 2 reactant entries
    std::vector<int> net_off, net_s, net_d;            // CSR net stoichiometry
    std::vector<int> dep_off, dep;                     // CSR dependents
};

static Model load(const char* path) {
    std::ifstream f(path);
    if (!f) { fprintf(stderr, "cannot open %s\n", path); exit(1); }
    Model m;
    f >> m.N >> m.M;
    m.x0.resize(m.N);
    for (auto& v : m.x0) f >> v;
    m.net_off.push_back(0);
    m.dep_off.push_back(0);
    for (int j = 0; j < m.M; ++j) {
        double c; int nr; f >> c >> nr;
        int s[2] = {0, 0}, n[2] = {0, 0};
        for (int k = 0; k < nr; ++k) f >> s[k] >> n[k];
        m.c.push_back(c); m.nr.push_back(nr);
        m.rs0.push_back(s[0]); m.rn0.push_back(n[0]); m.rs1.push_back(s[1]); m.rn1.push_back(n[1]);
        int nn; f >> nn;
        for (int k = 0; k < nn; ++k) { int a, d; f >> a >> d; m.net_s.push_back(a); m.net_d.push_back(d); }
        m.net_off.push_back((int)m.net_s.size());
        int nd; f >> nd;
        for (int k = 0; k < nd; ++k) { int r; f >> r; m.dep.push_back(r); }
        m.dep_off.push_back((int)m.dep.size());
        if (!f) { fprintf(stderr, "parse error at reaction %d\n", j); exit(1); }
    }
    return m;
}

struct Dev {
    int N, M, K;
    const double* c; const int *nr, *rs0, *rn0, *rs1, *rn1, *net_off, *net_s, *net_d, *dep_off, *dep;
    int* x;            // [N][K]
    PROP* a;           // [M][K]
    double* t;         // [K]
    ACC* a0;           // [K]
    unsigned long long* fired;  // [K]
    int* done;         // [K]
#ifdef FIXED
    double unit;          // 2^-shift
    int bits, B;          // reactions per block = 2^bits; B blocks, 0 = scan the reactions directly
    ACC* blk;             // [B][K]
#endif
    curandStatePhilox4_32_10_t* rng;  // [K]
};

__device__ __forceinline__ double comb(int x, int n) {
    if (n == 1) return (double)x;
    return x < 2 ? 0.0 : 0.5 * (double)x * (double)(x - 1);   // n == 2
}

#ifdef FIXED
// d.c holds the rate constants in units of 2^-shift. The counts are combined as integers, which leaves one
// double product and two conversions (double precision runs at 1/64 rate on consumer cards). The conversion
// rounds to nearest and saturates, so a value past LIMIT is seen as one.
__device__ __forceinline__ PROP prop(const Dev& d, int j, int k) {
    const int nr = __ldg(d.nr + j);
    unsigned long long h = 1;
    double v = __ldg(d.c + j);
    if (nr >= 1) {
        const unsigned x = d.x[(size_t)__ldg(d.rs0 + j) * d.K + k];
        const bool two = __ldg(d.rn0 + j) == 2;
        h = two ? (x < 2 ? 0ULL : (unsigned long long)x * (x - 1) / 2) : x;
        if (nr == 2) {
            const unsigned y = d.x[(size_t)__ldg(d.rs1 + j) * d.K + k];
            if (!two && __ldg(d.rn1 + j) == 1) h *= y;            // below 2^62
            else v *= comb((int)y, __ldg(d.rn1 + j));
        }
    }
    return h ? __double2ull_rn(v * (double)h) : 0ULL;
}
#else
__device__ __forceinline__ PROP prop(const Dev& d, int j, int k) {
    const int nr = __ldg(d.nr + j);
    double v = __ldg(d.c + j);
    if (nr >= 1) v *= comb(d.x[(size_t)__ldg(d.rs0 + j) * d.K + k], __ldg(d.rn0 + j));
    if (nr == 2) v *= comb(d.x[(size_t)__ldg(d.rs1 + j) * d.K + k], __ldg(d.rn1 + j));
    return (PROP)v;
}
#endif

__global__ void k_init(Dev d, unsigned long long seed) {
    int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= d.K) return;
    curand_init(seed, k, 0, &d.rng[k]);
    ACC s = 0;
#ifdef FIXED
    int over = 0;
    for (int b = 0; b < d.B; ++b) d.blk[(size_t)b * d.K + k] = 0;
    for (int j = 0; j < d.M; ++j) {
        PROP v = prop(d, j, k);
        d.a[(size_t)j * d.K + k] = v;
        if (d.B) d.blk[(size_t)(j >> d.bits) * d.K + k] += v;
        s += v;
        if (v >= LIMIT || s >= LIMIT) { over = 1; s = 0; }
    }
    d.a0[k] = s; d.t[k] = 0.0; d.fired[k] = 0; d.done[k] = over ? 2 : 0;
}

__global__ void k_run(Dev d, double T, int max_events, int* n_active, int* n_over) {
    int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= d.K) return;
    if (d.done[k]) { if (d.done[k] == 2) *n_over = 1; return; }
    curandStatePhilox4_32_10_t st = d.rng[k];
    double t = d.t[k];
    ACC a0 = d.a0[k];
    unsigned long long fired = d.fired[k];
    int finished = 0;
    for (int e = 0; e < max_events; ++e) {
        if (a0 == 0) { finished = 1; break; }                 // absorbing state
        double u1 = curand_uniform_double(&st);               // (0,1]
        t += -log(u1) / ((double)a0 * d.unit);
        if (t >= T) { finished = 1; break; }
        const unsigned long long hi = curand(&st), lo = curand(&st);
        ACC r = __umul64hi((hi << 32) | lo, a0), v;           // uniform integer in [0, a0): always lands on a
        int mu = 0;                                           // reaction, and never on one with propensity 0
        if (d.B) {
            int b = 0;
            while (r >= (v = d.blk[(size_t)b * d.K + k])) { r -= v; ++b; }
            mu = b << d.bits;
        }
        while (r >= (v = d.a[(size_t)mu * d.K + k])) { r -= v; ++mu; }
        for (int q = __ldg(d.net_off + mu); q < __ldg(d.net_off + mu + 1); ++q)
            d.x[(size_t)__ldg(d.net_s + q) * d.K + k] += __ldg(d.net_d + q);
        int cur = 0;                                          // dependents of one block follow each other, so
        ACC change = 0;                                       // its total is written once
        for (int q = __ldg(d.dep_off + mu); q < __ldg(d.dep_off + mu + 1); ++q) {
            const int j = __ldg(d.dep + q);
            const size_t i = (size_t)j * d.K + k;
            const PROP nv = prop(d, j, k), diff = nv - d.a[i];    // modulo 2^64: the totals come out right
            if (!diff) continue;
            d.a[i] = nv;
            a0 += diff;
            if (d.B) {
                const int b = j >> d.bits;
                if (b != cur) { d.blk[(size_t)cur * d.K + k] += change; cur = b; change = 0; }
                change += diff;
            }
            if (nv >= LIMIT || a0 >= LIMIT) finished = 2;
        }
        if (d.B) d.blk[(size_t)cur * d.K + k] += change;
        ++fired;
        if (finished) break;
    }
    d.rng[k] = st; d.t[k] = t; d.a0[k] = a0; d.fired[k] = fired;
    if (finished) d.done[k] = finished; else atomicAdd(n_active, 1);
    if (finished == 2) *n_over = 1;
}
#else
    for (int j = 0; j < d.M; ++j) { PROP v = prop(d, j, k); d.a[(size_t)j * d.K + k] = v; s += (ACC)v; }
    d.a0[k] = s; d.t[k] = 0.0; d.fired[k] = 0; d.done[k] = 0;
}

__global__ void k_run(Dev d, double T, int max_events, int* n_active) {
    int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= d.K || d.done[k]) return;
    curandStatePhilox4_32_10_t st = d.rng[k];
    double t = d.t[k];
    ACC a0 = d.a0[k];
    unsigned long long fired = d.fired[k];
    int finished = 0;
    for (int e = 0; e < max_events; ++e) {
        if ((fired & (RESYNC - 1)) == 0) {                    // exact resync of a0
            ACC s = 0;
            for (int j = 0; j < d.M; ++j) s += (ACC)d.a[(size_t)j * d.K + k];
            a0 = s;
        }
        if (a0 <= (ACC)0) { finished = 1; break; }            // absorbing state
        double u1 = curand_uniform_double(&st);               // (0,1]
        t += -log(u1) / (double)a0;
        if (t >= T) { finished = 1; break; }
        ACC target = (ACC)curand_uniform_double(&st) * a0, s = 0;
        int mu = d.M - 1;
        for (int j = 0; j < d.M; ++j) {
            s += (ACC)d.a[(size_t)j * d.K + k];
            if (s > target) { mu = j; break; }
        }
        // guard: rounding may pick a zero-propensity last reaction; step back to the last nonzero one
        while (mu > 0 && d.a[(size_t)mu * d.K + k] == (PROP)0) --mu;
        for (int q = __ldg(d.net_off + mu); q < __ldg(d.net_off + mu + 1); ++q)
            d.x[(size_t)__ldg(d.net_s + q) * d.K + k] += __ldg(d.net_d + q);
        for (int q = __ldg(d.dep_off + mu); q < __ldg(d.dep_off + mu + 1); ++q) {
            int j = __ldg(d.dep + q);
            size_t i = (size_t)j * d.K + k;
            PROP nv = prop(d, j, k);
            a0 += (ACC)nv - (ACC)d.a[i];
            d.a[i] = nv;
        }
        ++fired;
    }
    d.rng[k] = st; d.t[k] = t; d.a0[k] = a0; d.fired[k] = fired;
    if (finished) d.done[k] = 1; else atomicAdd(n_active, 1);
}
#endif

template <class T> static T* up(const std::vector<T>& v) {
    T* p; CK(cudaMalloc(&p, sizeof(T) * std::max<size_t>(v.size(), 1)));
    if (!v.empty()) CK(cudaMemcpy(p, v.data(), sizeof(T) * v.size(), cudaMemcpyHostToDevice));
    return p;
}

int main(int argc, char** argv) {
    if (argc < 4) { fprintf(stderr, "usage: %s MODEL.flat T_END N_TRAJ [SEED] [EVENTS_PER_LAUNCH]\n", argv[0]); return 2; }
    const char* path = argv[1];
    double T = atof(argv[2]);
    int K = atoi(argv[3]);
    unsigned long long seed = argc > 4 ? strtoull(argv[4], nullptr, 10) : 12345ULL;
    int epl = argc > 5 ? atoi(argv[5]) : 2000;

    Model m = load(path);
    // block (do not spin) while waiting for the GPU, so the host core sleeps: its energy is part of the GPU figure
    CK(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
    cudaDeviceProp p; CK(cudaGetDeviceProperties(&p, 0));
    Dev d{};
    d.N = m.N; d.M = m.M; d.K = K;
    d.c = up(m.c); d.nr = up(m.nr); d.rs0 = up(m.rs0); d.rn0 = up(m.rn0); d.rs1 = up(m.rs1); d.rn1 = up(m.rn1);
    d.net_off = up(m.net_off); d.net_s = up(m.net_s); d.net_d = up(m.net_d);
    d.dep_off = up(m.dep_off); d.dep = up(m.dep);
    std::vector<int> x((size_t)m.N * K);
    for (int i = 0; i < m.N; ++i) for (int k = 0; k < K; ++k) x[(size_t)i * K + k] = m.x0[i];
    d.x = up(x);
    CK(cudaMalloc(&d.a, sizeof(PROP) * (size_t)m.M * K));
    CK(cudaMalloc(&d.t, sizeof(double) * K)); CK(cudaMalloc(&d.a0, sizeof(ACC) * K));
    CK(cudaMalloc(&d.fired, sizeof(unsigned long long) * K)); CK(cudaMalloc(&d.done, sizeof(int) * K));
    CK(cudaMalloc(&d.rng, sizeof(curandStatePhilox4_32_10_t) * K));
    int* n_active; CK(cudaMallocManaged(&n_active, sizeof(int)));

    const int B = 128, G = (K + B - 1) / B;
#ifdef FIXED
    // the smallest rate constant is the smallest propensity a reaction can have (combinations are integers)
    double cmin = 1e300, sum = 0;
    for (int j = 0; j < m.M; ++j) {
        auto comb = [&](int s, int n) { double v = m.x0[s]; return n == 1 ? v : v < 2 ? 0.0 : 0.5 * v * (v - 1); };
        double v = m.c[j];
        if (v > 0 && v < cmin) cmin = v;
        if (m.nr[j] >= 1) v *= comb(m.rs0[j], m.rn0[j]);
        if (m.nr[j] == 2) v *= comb(m.rs1[j], m.rn1[j]);
        sum += v;
    }
    if (cmin == 1e300) cmin = 1;
    const int low = 12 - (int)floor(log2(cmin));              // cmin at least 2^12 units: rounded within 2^-13
    int shift = std::min(low + 20, 58 - (int)ceil(log2(sum + 1)));   // room for a0 to grow 16-fold at first
    d.bits = std::max(3, (int)lround(log2((double)m.M) / 2));
    d.B = m.M > BLOCK_MIN ? ((m.M - 1) >> d.bits) + 1 : 0;
    CK(cudaMalloc(&d.blk, sizeof(ACC) * (size_t)std::max(d.B, 1) * K));
    int* n_over; CK(cudaMallocManaged(&n_over, sizeof(int)));
    int restarts = 0;
#endif
    printf("@@ENERGY_START\n"); fflush(stdout);
    auto t0 = std::chrono::steady_clock::now();
    int launches = 0;
#ifdef FIXED
restart:
    if (shift < low) { fprintf(stderr, "propensities span too wide a range for 64-bit sums\n"); return 3; }
    d.unit = ldexp(1.0, -shift);
    { std::vector<double> c(m.c);
      for (auto& v : c) v = ldexp(v, shift);
      CK(cudaMemcpy((void*)d.c, c.data(), sizeof(double) * c.size(), cudaMemcpyHostToDevice)); }
    *n_over = 0;
#endif
    k_init<<<G, B>>>(d, seed);
    CK(cudaGetLastError()); CK(cudaDeviceSynchronize());
    do {
        *n_active = 0;
#ifdef FIXED
        k_run<<<G, B>>>(d, T, epl, n_active, n_over);
        CK(cudaGetLastError()); CK(cudaDeviceSynchronize());
        if (*n_over) {                                        // every trajectory starts again, with a coarser unit
            shift -= 6; ++restarts;
            CK(cudaMemcpy(d.x, x.data(), sizeof(int) * x.size(), cudaMemcpyHostToDevice));
            goto restart;
        }
#else
        k_run<<<G, B>>>(d, T, epl, n_active);
#endif
        CK(cudaGetLastError()); CK(cudaDeviceSynchronize());
        ++launches;
        if (launches % 200 == 0) fprintf(stderr, "launch %d: %d active\n", launches, *n_active);
    } while (*n_active > 0);
    auto t1 = std::chrono::steady_clock::now();
    double wall = std::chrono::duration<double>(t1 - t0).count();
    printf("@@ENERGY_STOP\n"); fflush(stdout);

    std::vector<unsigned long long> fired(K);
    CK(cudaMemcpy(fired.data(), d.fired, sizeof(unsigned long long) * K, cudaMemcpyDeviceToHost));
    CK(cudaMemcpy(x.data(), d.x, sizeof(int) * x.size(), cudaMemcpyDeviceToHost));
    unsigned long long ev = 0, evmin = ~0ULL, evmax = 0;
    for (auto f : fired) { ev += f; evmin = f < evmin ? f : evmin; evmax = f > evmax ? f : evmax; }
    int neg = 0;
    for (int v : x) neg += v < 0;

    // per-species mean and variance at T (first 64 species)
    std::ostringstream ms, vs;
    int ns = m.N < 64 ? m.N : 64;
    for (int i = 0; i < ns; ++i) {
        double s = 0, s2 = 0;
        for (int k = 0; k < K; ++k) { double v = x[(size_t)i * K + k]; s += v; s2 += v * v; }
        double mu = s / K;
        ms << (i ? "," : "") << mu;
        vs << (i ? "," : "") << (K > 1 ? (s2 - K * mu * mu) / (K - 1) : 0.0);
    }
    std::string name(path);
    size_t sl = name.find_last_of("/\\");
    if (sl != std::string::npos) name = name.substr(sl + 1);
    printf("{\"engine\":\"cuda_dm\",\"gpu\":\"%s\",\"model\":\"%s\",\"species\":%d,\"reactions\":%d,"
           "\"t_end\":%g,\"trajectories\":%d,\"seed\":%llu,\"acc\":\"%s\",\"prop\":\"%s\","
           "\"events_per_launch\":%d,\"launches\":%d,\"events\":%llu,\"events_min\":%llu,\"events_max\":%llu,"
           "\"negative_counts\":%d,\"sim_wall_s\":%.4f,\"events_per_s\":%.6g,"
           "\"mean\":[%s],\"var\":[%s]",
           p.name, name.c_str(), m.N, m.M, T, K, seed, TYPE_NAME(ACC), TYPE_NAME(PROP), epl, launches, ev, evmin, evmax, neg, wall, ev / wall,
           ms.str().c_str(), vs.str().c_str());
#ifdef FIXED
    printf(",\"shift\":%d,\"blocks\":%d,\"restarts\":%d", shift, d.B, restarts);
#endif
    if (mom_wanted()) {           // every species, merged-able central sums (include/ssa_moments.h)
        int MB = mom_batches();
        Mom* mm = mom_new(MB * m.N);
        for (int i = 0; i < m.N; ++i)
            for (int k = 0; k < K; ++k) mom_add(&mm[(size_t)(k % MB) * m.N + i], (double)x[(size_t)i * K + k]);
        mom_print_b(stdout, mm, m.N, MB);
        free(mm);
    }
    printf("}\n");
    return neg ? 1 : 0;
}
