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
// Model input: the flat tables written by stage0/bngnet.py --flat (canonical binomial convention).
// Output: progress on stderr; the LAST stdout line is one JSON object with "events", "sim_wall_s",
// trajectory counts and per-species mean/variance at the end time (for checking against CPU runs).
//
// Build (Developer environment of VS 2022 Build Tools):
//   nvcc -O3 -arch=sm_89 -o ssa_dm.exe ssa_dm.cu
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

#ifndef ACC
#define ACC double          // accumulator for a0 and the selection scan; -DACC=float to compare
#endif
#ifndef PROP
#define PROP float          // stored propensity type
#endif
#define RESYNC 1024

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
    curandStatePhilox4_32_10_t* rng;  // [K]
};

__device__ __forceinline__ double comb(int x, int n) {
    if (n == 1) return (double)x;
    return x < 2 ? 0.0 : 0.5 * (double)x * (double)(x - 1);   // n == 2
}

__device__ __forceinline__ PROP prop(const Dev& d, int j, int k) {
    const int nr = __ldg(d.nr + j);
    double v = __ldg(d.c + j);
    if (nr >= 1) v *= comb(d.x[(size_t)__ldg(d.rs0 + j) * d.K + k], __ldg(d.rn0 + j));
    if (nr == 2) v *= comb(d.x[(size_t)__ldg(d.rs1 + j) * d.K + k], __ldg(d.rn1 + j));
    return (PROP)v;
}

__global__ void k_init(Dev d, unsigned long long seed) {
    int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= d.K) return;
    curand_init(seed, k, 0, &d.rng[k]);
    ACC s = 0;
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
    printf("@@ENERGY_START\n"); fflush(stdout);
    auto t0 = std::chrono::steady_clock::now();
    k_init<<<G, B>>>(d, seed);
    CK(cudaGetLastError()); CK(cudaDeviceSynchronize());
    int launches = 0;
    do {
        *n_active = 0;
        k_run<<<G, B>>>(d, T, epl, n_active);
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
           p.name, name.c_str(), m.N, m.M, T, K, seed, sizeof(ACC) == 8 ? "double" : "float",
           sizeof(PROP) == 8 ? "double" : "float", epl, launches, ev, evmin, evmax, neg, wall, ev / wall,
           ms.str().c_str(), vs.str().c_str());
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
