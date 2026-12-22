// Ensemble SSA on the GPU for the model IR v2 (docs/work_plan.md W4): the dm_gpu engine's path for models that
// are not plain mass action at one time (plain ones keep ssa_dm.cu, so earlier results reproduce).
//
// Input: the `ssair 1` text of compiler/ir.py to_text (the same file study/hybrid.c reads): compartments with
// constant, exponential or linear volume and division (binomial, or kept for replicated species), mass action of
// any order with volume and parameter scales, rate laws as stack programs, time and state events (triggers that
// read t or a varying volume found by an exact crossing search, cascades, random draws in assignments),
// observables and an output grid.
//
// Method: one thread = one trajectory, the direct method with thinning (exact). A reaction whose propensity reads
// neither t nor a varying volume keeps its exact propensity; one that does carries an upper bound over the
// current window (volumes change by at most DV = 1 %, time by at most T/100, ending at grid times, time events and
// divisions), from interval arithmetic with the counts fixed (the state does not change between candidates).
// Candidates come at rate A = sum of the stored values, reaction j with probability a_j / A, accepted with
// probability a_j(x, V(t), t) / bound_j. After a reaction fires, only the reactions that read a changed species
// are recomputed; events, divisions and windows recompute all. A is kept incrementally and resummed every
// RESYNC reactions. State events are checked after every reaction and at every stop; a trigger that reads t or a
// varying volume is also searched for its first crossing before each candidate (interval subdivision to 1e-13
// relative; the pending candidate is dropped: memoryless). Double precision throughout.
//
// Above 2 GS reactions, the selection scans double sums of groups of GS = 16 reactions, then one group (consumer GPUs run double at
// 1/64 of the float rate, so a flat double scan costs M/2 slow additions per event); the group sums are kept
// incrementally and resummed with A.
//
// Output: progress on stderr; the LAST stdout line is one JSON object: events (reactions fired), candidates,
// model events, divisions, windows, sim_wall_s, mean/var of the species at T, and with SSA_MOMENTS the
// merge-ready central sums of every species and observable at every grid time (grid-time major), as hybrid.c.
//
// Build: stage0/cuda/build.bat (nvcc -O3 -arch=sm_89 -o ssa_ir.exe ssa_ir.cu)
// Run:   ssa_ir.exe MODEL.txt T_END N_TRAJ [SEED] [BATCH]
// With -DSSA_IR_WORKER: ssa_ir_worker.exe MODEL.txt T_END, then one
// "N_TRAJ SEED" request per line on stdin. EOF releases the context.
// W3b: -DSSA_IR_ODE builds ssa_ode.exe with the same CLI, accepting only ssair 2.
// It shares the IR loader and evaluator and uses the integrated hazard solver in ssa_ode.cuh.
//
// RNG: cuRAND Philox4x32-10, one subsequence per trajectory (global trajectory index).
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <climits>
#include <cerrno>
#include <cmath>
#include <cstring>
#include <vector>
#include <string>
#include <chrono>
#include <algorithm>
#include <cuda_runtime.h>
#include <curand_kernel.h>
#include <math_constants.h>
#include "../../include/ssa_moments.h"
#undef INFINITY
#define INFINITY CUDART_INF     // (MSVC's macro is a float overflow)

#define CK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { \
    fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(e_), __FILE__, __LINE__); exit(1);} } while (0)

#define MAXS 64        // program stack depth (longer programs are refused)
#define MAXC 8         // compartments
#define MAXA 64        // assignments per event
#define CSTACK 80      // crossing-search stack (depth ~50 reaches 1e-13 relative)
#define RESYNC 1024
#define GS 16          // reactions per group sum (the selection scans group sums, then one group)
#define TOL 1e-13

enum { OP_N, OP_C, OP_P, OP_V, OP_T, OP_ADD, OP_SUB, OP_MUL, OP_DIV, OP_POW, OP_NEG, OP_EXP, OP_LOG, OP_SIN, OP_COS,
       OP_TAN, OP_TANH, OP_ABS, OP_FLOOR, OP_CEIL, OP_NOT, OP_LT, OP_LE, OP_GT, OP_GE, OP_EQ, OP_NE, OP_AND, OP_OR,
       OP_PW, OP_DRAW, NOPS };
struct Op { int op, i; double v; };
struct Prog { int off, n; };

#ifdef SSA_IR_ODE
constexpr int MAX_RULES = 16;
struct Rule { int param, idx; Prog rhs; };
static void die(const char* m) { fprintf(stderr, "ssa_ode: %s\n", m); exit(2); }
#else
static void die(const char* m) { fprintf(stderr, "ssa_ir: %s\n", m); exit(2); }
#endif

// ---- host model ----
struct HModel {
#ifdef SSA_IR_ODE
    std::vector<Rule> rules;
#endif
    int N = 0, M = 0, NC = 0, NP = 0, NE = 0, NO = 0, G = 0;
    std::vector<double> x0, grid, P0;
    std::vector<int> scomp, part;
    std::vector<double> csize, crate, cat, creset; std::vector<int> ckind;
    std::vector<Op> ops;
    // reactions
    std::vector<int> isprog, re_off{0}, re_s, re_n, sc_off{0}, sc_k, sc_i, net_off{0}, net_s, net_d, vt;
    std::vector<double> c, sc_e;
    std::vector<Prog> rprog;
    // events
    std::vector<int> ekind, einit, a_off{0}, a_t, a_i, econt; std::vector<double> et; std::vector<Prog> etrig, aprog;
    std::vector<Prog> obs;
    std::vector<int> rdep_off{0}, rdep;      // reaction -> reactions to recompute after it fires
    std::vector<char> freesp;
    std::vector<int> ishop, hsrc, hs_off{0}, hs;   // W6 lattices: hops, grouped by source species
    std::vector<int> svox; int nvox = 0;          // the voxel of each species (-1 well mixed)
    int maxops = 1, nvary = 0, tdep = 0, nct = 0;
};

static FILE* F;
static double num() { char b[64]; if (fscanf(F, "%63s", b) != 1) die("unexpected end of model"); return strtod(b, nullptr); }
static int inum() { return (int)num(); }
static Prog read_prog(HModel& m) {
    Prog p; p.off = (int)m.ops.size(); p.n = inum();
    int depth = 0, top = 0;          // the stack depth the program needs (a lattice total is long but shallow)
    for (int k = 0; k < p.n; ++k) {
        Op o; o.op = inum(); o.v = num();
        if (o.op < 0 || o.op >= NOPS) die("bad opcode");
#ifdef SSA_IR_ODE
        if ((o.op != OP_C && (!(o.v >= 0) || o.v > INT_MAX || o.v != floor(o.v))) ||
            (o.op == OP_N && o.v >= m.N) || (o.op == OP_P && o.v >= m.NP) ||
            (o.op == OP_V && o.v >= m.NC) || o.op == OP_DRAW) die("invalid program input");
        double nargs = o.op <= OP_T ? 0 : o.op == OP_PW ? 2 * o.v + 1 : (o.op == OP_AND || o.op == OP_OR) ? o.v :
                       (o.op >= OP_NEG && o.op <= OP_NOT) ? 1 : 2;
        if (top < nargs) die("stack underflow in ssair 2 program");
#endif
        o.i = o.op == OP_C ? 0 : (int)o.v;
        m.ops.push_back(o);
        if (o.op <= OP_T) top++;
        else if (o.op <= OP_POW || (o.op >= OP_LT && o.op <= OP_NE)) top--;
        else if (o.op == OP_AND || o.op == OP_OR) top -= o.i - 1;
        else if (o.op == OP_PW) top -= 2 * o.i;
        else if (o.op == OP_DRAW) top -= (o.i & 7) - 1;
        depth = std::max(depth, top);
    }
    m.maxops = std::max(m.maxops, depth);
#ifdef SSA_IR_ODE
    if (top != 1 || depth > MAXS) die("invalid stack size or stack deeper than 64");
#endif
    return p;
}

#ifdef SSA_IR_ODE
static void check_smooth(const HModel& m, Prog p) {
    for (int j = 0; j < p.n; ++j) {
        Op op = m.ops[p.off + j];
        if (op.op > OP_TANH || !std::isfinite(op.v)) die("rate rules require smooth deterministic programs");
    }
}

static void load_rules(HModel& m) {
    char tag[16];
    if (fscanf(F, "%15s", tag) != 1 || strcmp(tag, "rules")) die("missing ssair 2 rate rules");
    int nr = inum();
    if (nr < 1 || nr > MAX_RULES) die("requires 1 to 16 rate rules");
    std::vector<char> driven(m.N + m.NP, 0);
    for (int i = 0; i < nr; ++i) {
        Rule r;
        r.param = inum(); r.idx = inum();
        if ((r.param != 0 && r.param != 1) || r.idx < 0 || r.idx >= (r.param ? m.NP : m.N)) die("invalid rule target");
        int key = (r.param ? m.N : 0) + r.idx;
        if (driven[key]) die("duplicate rate rule target");
        driven[key] = 1;
        r.rhs = read_prog(m);
        check_smooth(m, r.rhs);
        m.rules.push_back(r);
    }
    if (fscanf(F, "%15s", tag) == 1) die("unexpected data after rate rules");
    for (int i = 0; i < m.N; ++i)
        if (!std::isfinite(m.x0[i]) || m.x0[i] < 0 || (!driven[i] && m.x0[i] != floor(m.x0[i]))) die("invalid x0");
    for (double v : m.P0) if (!std::isfinite(v)) die("invalid initial parameter");
    for (int i = 0; i < m.G; ++i)
        if (!std::isfinite(m.grid[i]) || m.grid[i] < 0 || (i && m.grid[i] < m.grid[i-1])) die("invalid output grid");
    for (int s : m.net_s) if (s < 0 || s >= m.N || driven[s]) die("invalid jump target");
    for (int s : m.re_s) if (s < 0 || s >= m.N || driven[s]) die("invalid integer reactant");
    for (double v : m.c) if (!std::isfinite(v) || v < 0) die("invalid rate coefficient");
    for (Prog p : m.rprog) check_smooth(m, p);
}
#endif

static HModel load(const char* path) {
    F = fopen(path, "r");
    if (!F) die("cannot open model");
    char tag[16];
    if (fscanf(F, "%15s", tag) != 1 || strcmp(tag, "ssair")) die("not an ssair model (plain models go to ssa_dm)");
    int version = inum();
    HModel m;
    m.N = inum(); m.M = inum(); m.NC = inum(); m.NP = inum(); m.NE = inum(); m.NO = inum(); m.G = inum();
#ifdef SSA_IR_ODE
    if (version != 2) die("requires ssair 2");
    if (m.G < 1 || m.N < 0 || m.M < 0 || m.NP < 0 || m.NC < 0 || m.NO < 0 || m.NE) die("invalid header or events");
#else
    if (version != 1) die("ssair version");
    if (m.G < 1 || m.NC < 1) die("bad header");
#endif
    if (m.NC > MAXC) die("more than 8 compartments");
    m.x0.resize(m.N); m.scomp.resize(m.N); m.part.resize(m.N); m.grid.resize(m.G);
    for (auto& v : m.x0) v = num();
    for (auto& v : m.scomp) v = inum();
    for (auto& v : m.part) v = inum();
    for (auto& v : m.grid) v = num();
    for (int c = 0; c < m.NC; ++c) {
        m.csize.push_back(num()); m.ckind.push_back(inum()); m.crate.push_back(num()); m.cat.push_back(num());
        m.creset.push_back(num());
#ifdef SSA_IR_ODE
        if (m.ckind[c] || m.cat[c] || !std::isfinite(m.csize[c]) || m.csize[c] <= 0)
            die("requires fixed positive volumes without division");
#endif
        if (m.ckind[c] == 0) m.cat[c] = 0;
        if (m.cat[c] > 0 && m.crate[c] <= 0) die("division needs a growing compartment");
        m.nvary += m.ckind[c] != 0;
    }
    for (int k = 0; k < m.NP; ++k) m.P0.push_back(num());
    std::vector<std::vector<int>> reads(m.M);
    for (int j = 0; j < m.M; ++j) {
        int ip = inum(); m.isprog.push_back(ip);
        int vt = 0;
        if (!ip) {
            m.c.push_back(num()); m.rprog.push_back(Prog{0, 0});
            int nre = inum();
            for (int k = 0; k < nre; ++k) { int s = inum(), n = inum(); m.re_s.push_back(s); m.re_n.push_back(n); reads[j].push_back(s); }
            int nsc = inum();
            for (int k = 0; k < nsc; ++k) {
                int kind = inum(), idx = inum(); double e = num();
#ifdef SSA_IR_ODE
                if ((kind != 0 && kind != 1) || idx < 0 || idx >= (kind ? m.NP : m.NC) || !std::isfinite(e))
                    die("invalid scale");
#endif
                m.sc_k.push_back(kind); m.sc_i.push_back(idx); m.sc_e.push_back(e);
                if (kind == 0 && m.ckind[idx]) vt = 1;
            }
        } else {
            m.c.push_back(0);
            Prog p = read_prog(m); m.rprog.push_back(p);
            for (int k = 0; k < p.n; ++k) {
                const Op& o = m.ops[p.off + k];
                if (o.op == OP_N && std::find(reads[j].begin(), reads[j].end(), o.i) == reads[j].end()) reads[j].push_back(o.i);
                if (o.op == OP_T) { vt = 1; m.tdep = 1; }
                if (o.op == OP_V && m.ckind[o.i]) vt = 1;
            }
        }
        m.re_off.push_back((int)m.re_s.size()); m.sc_off.push_back((int)m.sc_k.size());
        int nn = inum();
        for (int k = 0; k < nn; ++k) { m.net_s.push_back(inum()); m.net_d.push_back(inum()); }
        m.net_off.push_back((int)m.net_s.size());
        m.vt.push_back(vt);
    }
    for (int e = 0; e < m.NE; ++e) {
        int kind = inum(); m.ekind.push_back(kind);
        int cont = 0;
        if (kind == 0) { m.et.push_back(num()); m.etrig.push_back(Prog{0, 0}); }
        else {
            m.et.push_back(0); Prog p = read_prog(m); m.etrig.push_back(p);
            for (int k = 0; k < p.n; ++k) {
                const Op& o = m.ops[p.off + k];
                if (o.op == OP_T || (o.op == OP_V && m.ckind[o.i])) cont = 1;
            }
        }
        m.econt.push_back(cont); m.nct += cont;
        m.einit.push_back(inum());
        int na = inum();
        if (na > MAXA) die("more than 64 assignments in one event");
        for (int a = 0; a < na; ++a) { m.a_t.push_back(inum()); m.a_i.push_back(inum()); m.aprog.push_back(read_prog(m)); }
        m.a_off.push_back((int)m.a_t.size());
    }
    for (int o = 0; o < m.NO; ++o) m.obs.push_back(read_prog(m));
#ifdef SSA_IR_ODE
    load_rules(m);
    fclose(F);
#else
    m.ishop.assign(m.M + 1, 0);
    char key[16];
    if (fscanf(F, "%15s", key) == 1 && !strcmp(key, "hops")) {      // W6: the lattice's diffusion hops
        int nh = inum();
        for (int q = 0; q < nh; ++q) {
            int j = inum();
            if (j < 0 || j >= m.M || m.isprog[j] || m.re_off[j + 1] - m.re_off[j] != 1 || m.re_n[m.re_off[j]] != 1)
                die("a hop must be first-order mass action");
            m.ishop[j] = 1;
        }
        std::vector<int> cnt(m.N, 0), grp(m.N, -1);
        for (int j = 0; j < m.M; ++j) if (m.ishop[j]) cnt[m.re_s[m.re_off[j]]]++;
        for (int i = 0; i < m.N; ++i) if (cnt[i]) {
            if (cnt[i] > 16) die("more than 16 hops out of one species");
            grp[i] = (int)m.hsrc.size(); m.hsrc.push_back(i); m.hs_off.push_back(m.hs_off.back() + cnt[i]);
        }
        m.hs.assign(m.hs_off.back(), 0);
        std::vector<int> fill(m.hsrc.size(), 0);
        for (int j = 0; j < m.M; ++j) if (m.ishop[j]) { int g = grp[m.re_s[m.re_off[j]]]; m.hs[m.hs_off[g] + fill[g]++] = j; }
        if (fscanf(F, "%15s", key) == 1 && !strcmp(key, "voxels")) {
            m.nvox = inum(); m.svox.resize(m.N);
            for (auto& v : m.svox) v = inum();
        }
    }
    fclose(F);
    if (m.maxops > MAXS) die("a program needs a stack deeper than 64");
    // reaction -> reactions that read a species it changes
    for (int j = 0; j < m.M; ++j) {
        std::vector<int> d;
        for (int k = 0; k < m.M; ++k) {
            bool hit = false;
            for (int q = m.net_off[j]; q < m.net_off[j + 1] && !hit; ++q)
                hit = std::find(reads[k].begin(), reads[k].end(), m.net_s[q]) != reads[k].end();
            if (hit) d.push_back(k);
        }
        m.rdep.insert(m.rdep.end(), d.begin(), d.end());
        m.rdep_off.push_back((int)m.rdep.size());
    }
    m.freesp.assign(m.N + 1, 1);
    for (int j = 0; j < m.M; ++j) {
        for (int s : reads[j]) m.freesp[s] = 0;
        for (int q = m.net_off[j]; q < m.net_off[j + 1]; ++q) m.freesp[m.net_s[q]] = 0;
    }
#endif
    return m;
}

// ---- device model ----
struct DM {
#ifdef SSA_IR_ODE
    int nr;
    const Rule* rules;
#endif
    int N, M, NC, NP, NE, NO, G, NTE, NSE, nct, win, tdep, ndivc, grp, K;   // grp: group sums (M > 2 GS)   // K: trajectories in this batch
    double T, twin, dv;
    // W6: operator splitting of a lattice's hops (split_on, step sdt) and tau-leaping (tau_on, eps, stab)
    int split_on, split_levels, nhs, tau_on;
    double sdt, eps, stab;
    const int *ishop, *hsrc, *hs_off, *hs;
    double *dx, *nspl, *xend, *tmu, *tsg, *tgs, *txn;   // dx, tmu.. : [N][K]
    char* tcrit;                                        // [M][K]
    int *ns, *xleft;
    unsigned long long *hops, *draws, *nrm, *leaps, *retries;
    double* hcur;                                       // the current split step's length
    // voxel-parallel splitting (k_vox): per voxel its species, hop groups and reactions; per-thread RNG states
    int nvox;
    const int *sv_off, *sv, *gv_off, *gv, *rv_off, *rv;
    curandStatePhilox4_32_10_t* rngv;
    const Op* ops;
    const double *x0, *grid, *P0, *csize, *crate, *cat, *creset, *c, *sc_e, *et;
    const int *scomp, *part, *ckind, *isprog, *re_off, *re_s, *re_n, *sc_off, *sc_k, *sc_i, *net_off, *net_s, *net_d, *vt;
    const int *einit, *a_off, *a_t, *a_i, *econt, *tev, *sev, *rdep_off, *rdep;
    const Prog *rprog, *etrig, *aprog, *obs;
    const char* freesp;
    // per-trajectory state, [index][K]
    double *x, *P, *a, *gsum, *tb, *tdiv, *rec;   // gsum: [ceil(M/GS)][K]; rec: [G][N+NO][K]
    char* evp;
    double *t, *A, *wst, *wend;
    int *gi, *ti, *done;
    unsigned long long *fired, *cand, *mev, *ndiv, *nwin;
    curandStatePhilox4_32_10_t* rng;
};

// a thread's view: index into [i][K]
#define X(i) d.x[(size_t)(i) * d.K + k]
#define PP(i) d.P[(size_t)(i) * d.K + k]
#define AA(j) d.a[(size_t)(j) * d.K + k]
#define GG(g) d.gsum[(size_t)(g) * d.K + k]

struct Thr {      // registers / local memory of one thread
    double V[MAXC], vl[MAXC], vh[MAXC];
    double sl[MAXS + 2], sh[MAXS + 2];
    curandStatePhilox4_32_10_t st;
};

__device__ __forceinline__ double unif(Thr& h) { return curand_uniform_double(&h.st); }       // (0, 1]
__device__ __forceinline__ double gauss(Thr& h) { return curand_normal_double(&h.st); }

// ---- random draws (SBML distrib; compiler/ir.py DISTS order, as hybrid.c) ----
__device__ double gamma_d(Thr& h, double kk) {
    double boost = 1;
    if (kk < 1) { boost = pow(unif(h), 1 / kk); kk += 1; }
    double dd = kk - 1.0 / 3, cc = 1 / sqrt(9 * dd);
    for (;;) {
        double z, v;
        do { z = gauss(h); v = 1 + cc * z; } while (v <= 0);
        v = v * v * v;
        double u = unif(h);
        if (u < 1 - 0.0331 * z * z * z * z || log(u) < 0.5 * z * z + dd * (1 - v + log(v))) return dd * v * boost;
    }
}
__device__ double binom_d(Thr& h, double n, double p) {
    double kk = 0;
    n = floor(n + 0.5);
    while (n > 64) {
        double a = 1 + floor(n / 2), b = n + 1 - a, ga = gamma_d(h, a), X_ = ga / (ga + gamma_d(h, b));
        if (X_ >= p) { n = a - 1; p = p / X_; } else { kk += a; n = b - 1; p = (p - X_) / (1 - X_); }
    }
    for (int i = 0; i < (int)n; ++i) kk += unif(h) < p;
    return kk;
}
__device__ double pois_d(Thr& h, double mu) {
    double kk = 0;
    while (mu > 16) {
        double mm = floor(7 * mu / 8), X_ = gamma_d(h, mm);
        if (X_ < mu) { kk += mm; mu -= X_; } else return kk + binom_d(h, mm - 1, mu / X_);
    }
    double L = exp(-mu), q = 1;
    int j = -1;
    do { ++j; q *= unif(h); } while (q > L);
    return kk + j;
}
__device__ double draw_dist(Thr& h, int kind, int n, const double* a) {
    const int arity[12] = {2, 2, 1, 2, 1, 2, 1, 1, 1, 2, 2, 2};
    double q0, q1, lo = -INFINITY, hi = INFINITY;
    if (kind < 0 || kind > 11) return NAN;
    int kk = arity[kind];
    if (n == 1 && kk == 2 && (kind == 5 || kind == 9)) { q0 = 0; q1 = a[0]; }
    else if (n == kk) { q0 = a[0]; q1 = kk > 1 ? a[1] : 0; }
    else if (n == kk + 2) { q0 = a[0]; q1 = kk > 1 ? a[1] : 0; lo = a[kk]; hi = a[kk + 1]; }
    else return NAN;
    for (long it = 0; it < 10000000; ++it) {
        double v, u;
        switch (kind) {
        case 0: v = q0 + q1 * gauss(h); break;
        case 1: v = q0 + (q1 - q0) * unif(h); break;
        case 2: v = -log(unif(h)) / q0; break;
        case 3: v = q1 * gamma_d(h, q0); break;
        case 4: v = pois_d(h, q0); break;
        case 5: v = q0 + q1 * tan(3.141592653589793 * (unif(h) - 0.5)); break;
        case 6: v = 2 * gamma_d(h, q0 / 2); break;
        case 7: v = q0 * sqrt(-2 * log(unif(h))); break;
        case 8: v = unif(h) < q0; break;
        case 9: u = unif(h) - 0.5; v = q0 - q1 * (u < 0 ? -1 : 1) * log(1 - 2 * fabs(u)); break;
        case 10: v = exp(q0 + q1 * gauss(h)); break;
        default: v = binom_d(h, q0, q1); break;
        }
        if (v >= lo && v <= hi) return v;
    }
    return NAN;
}

// ---- point evaluation (x from the trajectory's state; draws only when `rng` is set) ----
__device__ double peval(const DM& d, int k, Prog p, const double* V, double t, Thr& h, bool rng) {
    double* s = h.sl;
    int sp = 0;
    for (int q = 0; q < p.n; ++q) {
        const Op o = d.ops[p.off + q];
        double a, b;
        switch (o.op) {
        case OP_N: s[sp++] = X(o.i); break;
        case OP_C: s[sp++] = o.v; break;
        case OP_P: s[sp++] = PP(o.i); break;
        case OP_V: s[sp++] = V[o.i]; break;
        case OP_T: s[sp++] = t; break;
        case OP_NEG: s[sp - 1] = -s[sp - 1]; break;
        case OP_EXP: s[sp - 1] = exp(s[sp - 1]); break;
        case OP_LOG: s[sp - 1] = log(s[sp - 1]); break;
        case OP_SIN: s[sp - 1] = sin(s[sp - 1]); break;
        case OP_COS: s[sp - 1] = cos(s[sp - 1]); break;
        case OP_TAN: s[sp - 1] = tan(s[sp - 1]); break;
        case OP_TANH: s[sp - 1] = tanh(s[sp - 1]); break;
        case OP_ABS: s[sp - 1] = fabs(s[sp - 1]); break;
        case OP_FLOOR: s[sp - 1] = floor(s[sp - 1]); break;
        case OP_CEIL: s[sp - 1] = ceil(s[sp - 1]); break;
        case OP_NOT: s[sp - 1] = s[sp - 1] == 0; break;
        case OP_AND: case OP_OR: {
            int n = o.i, r = o.op == OP_AND;
            for (int u = sp - n; u < sp; ++u) { int v = s[u] != 0; r = o.op == OP_AND ? (r && v) : (r || v); }
            sp -= n; s[sp++] = r; break;
        }
        case OP_PW: {
            int n = o.i, base = sp - (2 * n + 1);
            double out = s[sp - 1];
            for (int u = 0; u < n; ++u) if (s[base + 2 * u + 1] != 0) { out = s[base + 2 * u]; break; }
            sp = base; s[sp++] = out; break;
        }
        case OP_DRAW: {
            int n = o.i % 8;
            sp -= n;
            double args[4] = {0, 0, 0, 0};
            for (int u = 0; u < n && u < 4; ++u) args[u] = s[sp + u];
            s[sp] = rng ? draw_dist(h, o.i / 8, n, args) : NAN; sp++;
            break;
        }
        default:
            b = s[--sp]; a = s[sp - 1];
            switch (o.op) {
            case OP_ADD: a = a + b; break;
            case OP_SUB: a = a - b; break;
            case OP_MUL: a = a * b; break;
            case OP_DIV: a = a / b; break;
            case OP_POW: a = pow(a, b); break;
            case OP_LT: a = a < b; break;
            case OP_LE: a = a <= b; break;
            case OP_GT: a = a > b; break;
            case OP_GE: a = a >= b; break;
            case OP_EQ: a = a == b; break;
            case OP_NE: a = a != b; break;
            }
            s[sp - 1] = a;
        }
    }
    return s[0];
}

// ---- interval evaluation, counts fixed at the state (compiler/ir.py run_interval; hybrid.c ieval) ----
__device__ __forceinline__ double mn4(double a, double b, double c, double e) { return fmin(fmin(a, b), fmin(c, e)); }
__device__ __forceinline__ double mx4(double a, double b, double c, double e) { return fmax(fmax(a, b), fmax(c, e)); }
__device__ __forceinline__ double zmul(double a, double b) { return (a == 0 || b == 0) ? 0 : a * b; }
__device__ void imul(double al, double ah, double bl, double bh, double* l, double* hh) {
    double p1 = zmul(al, bl), p2 = zmul(al, bh), p3 = zmul(ah, bl), p4 = zmul(ah, bh);
    *l = mn4(p1, p2, p3, p4); *hh = mx4(p1, p2, p3, p4);
}
__device__ void ipow(double al, double ah, double p, double* l, double* hh) {
    if (al >= 0) {
        if (p >= 0) { *l = (al == 0 && p == 0) ? 1 : pow(al, p); *hh = pow(ah, p); }
        else { *l = ah > 0 ? pow(ah, p) : INFINITY; *hh = al > 0 ? pow(al, p) : INFINITY; }
        return;
    }
    if (p == floor(p)) {
        if (p < 0 && ah >= 0) { *l = -INFINITY; *hh = INFINITY; return; }
        double a = pow(al, p), b = pow(ah, p);
        *l = fmin(a, b); *hh = fmax(a, b);
        if (ah >= 0) { *l = fmin(*l, 0.0); *hh = fmax(*hh, 0.0); }
        return;
    }
    *l = -INFINITY; *hh = INFINITY;
}
__device__ void isin(double l, double hh, double* lo, double* hi) {
    const double PI = 3.141592653589793;
    if (!isfinite(l) || !isfinite(hh) || hh - l >= 2 * PI) { *lo = -1; *hi = 1; return; }
    double a = sin(l), b = sin(hh);
    *lo = fmin(a, b); *hi = fmax(a, b);
    if (PI / 2 + 2 * PI * ceil((l - PI / 2) / (2 * PI)) <= hh) *hi = 1;
    if (-PI / 2 + 2 * PI * ceil((l + PI / 2) / (2 * PI)) <= hh) *lo = -1;
}
__device__ __forceinline__ int itrue(double l, double hh) { return l > 0 || hh < 0; }
__device__ __forceinline__ int ifalse(double l, double hh) { return l == 0 && hh == 0; }

__device__ void ieval(const DM& d, int k, Prog p, const double* vl, const double* vh, double tl, double th, Thr& h,
                      double* lo, double* hi) {
    const double PI = 3.141592653589793;
    double *sl = h.sl, *sh = h.sh;
    int sp = 0;
    for (int q = 0; q < p.n; ++q) {
        const Op o = d.ops[p.off + q];
        double l, hh;
        switch (o.op) {
        case OP_N: sl[sp] = sh[sp] = X(o.i); sp++; break;
        case OP_C: { double v = isnan(o.v) ? 0 : o.v; sl[sp] = sh[sp] = v; sp++; break; }
        case OP_P: sl[sp] = sh[sp] = PP(o.i); sp++; break;
        case OP_V: sl[sp] = vl[o.i]; sh[sp++] = vh[o.i]; break;
        case OP_T: sl[sp] = tl; sh[sp++] = th; break;
        case OP_DRAW: sp -= o.i % 8; sl[sp] = -INFINITY; sh[sp++] = INFINITY; break;
        case OP_NEG: l = sl[sp - 1]; sl[sp - 1] = -sh[sp - 1]; sh[sp - 1] = -l; break;
        case OP_EXP: sl[sp - 1] = exp(fmin(sl[sp - 1], 700.0)); sh[sp - 1] = sh[sp - 1] < 700 ? exp(sh[sp - 1]) : INFINITY; break;
        case OP_LOG: sl[sp - 1] = sl[sp - 1] > 0 ? log(sl[sp - 1]) : -INFINITY; sh[sp - 1] = sh[sp - 1] > 0 ? log(sh[sp - 1]) : -INFINITY; break;
        case OP_TANH: sl[sp - 1] = tanh(sl[sp - 1]); sh[sp - 1] = tanh(sh[sp - 1]); break;
        case OP_FLOOR: sl[sp - 1] = floor(sl[sp - 1]); sh[sp - 1] = floor(sh[sp - 1]); break;
        case OP_CEIL: sl[sp - 1] = ceil(sl[sp - 1]); sh[sp - 1] = ceil(sh[sp - 1]); break;
        case OP_ABS:
            l = sl[sp - 1]; hh = sh[sp - 1];
            if (l >= 0) {} else if (hh <= 0) { sl[sp - 1] = -hh; sh[sp - 1] = -l; } else { sl[sp - 1] = 0; sh[sp - 1] = fmax(-l, hh); }
            break;
        case OP_SIN: isin(sl[sp - 1], sh[sp - 1], &sl[sp - 1], &sh[sp - 1]); break;
        case OP_COS: isin(sl[sp - 1] + PI / 2, sh[sp - 1] + PI / 2, &sl[sp - 1], &sh[sp - 1]); break;
        case OP_TAN:
            l = sl[sp - 1]; hh = sh[sp - 1];
            if (!isfinite(l) || !isfinite(hh) || PI / 2 + PI * ceil((l - PI / 2) / PI) <= hh) { sl[sp - 1] = -INFINITY; sh[sp - 1] = INFINITY; }
            else { sl[sp - 1] = tan(l); sh[sp - 1] = tan(hh); }
            break;
        case OP_NOT:
            l = sl[sp - 1]; hh = sh[sp - 1];
            if (itrue(l, hh)) sl[sp - 1] = sh[sp - 1] = 0; else if (ifalse(l, hh)) sl[sp - 1] = sh[sp - 1] = 1; else { sl[sp - 1] = 0; sh[sp - 1] = 1; }
            break;
        case OP_AND: case OP_OR: {
            int n = o.i, all_t = 1, all_f = 1, any_t = 0, any_f = 0;
            for (int u = sp - n; u < sp; ++u) {
                int t1 = itrue(sl[u], sh[u]), f1 = ifalse(sl[u], sh[u]);
                all_t &= t1; all_f &= f1; any_t |= t1; any_f |= f1;
            }
            sp -= n;
            if (o.op == OP_AND) { if (all_t) l = hh = 1; else if (any_f) l = hh = 0; else { l = 0; hh = 1; } }
            else { if (any_t) l = hh = 1; else if (all_f) l = hh = 0; else { l = 0; hh = 1; } }
            sl[sp] = l; sh[sp++] = hh; break;
        }
        case OP_PW: {
            int n = o.i, base = sp - (2 * n + 1), dn = 0;
            l = INFINITY; hh = -INFINITY;
            for (int u = 0; u < n; ++u) {
                int v = base + 2 * u, c = v + 1;
                if (ifalse(sl[c], sh[c])) continue;
                l = fmin(l, sl[v]); hh = fmax(hh, sh[v]);
                if (itrue(sl[c], sh[c])) { dn = 1; break; }
            }
            if (!dn) { l = fmin(l, sl[sp - 1]); hh = fmax(hh, sh[sp - 1]); }
            sp = base; sl[sp] = l; sh[sp++] = hh; break;
        }
        default: {
            double cl = sl[--sp], ch = sh[sp], al = sl[sp - 1], ah = sh[sp - 1];
            switch (o.op) {
            case OP_ADD: l = al + cl; hh = ah + ch; break;
            case OP_SUB: l = al - ch; hh = ah - cl; break;
            case OP_MUL: imul(al, ah, cl, ch, &l, &hh); break;
            case OP_DIV:
                if (cl <= 0 && ch >= 0) { l = -INFINITY; hh = INFINITY; } else imul(al, ah, 1 / ch, 1 / cl, &l, &hh);
                break;
            case OP_POW:
                if (cl == ch) ipow(al, ah, cl, &l, &hh);
                else if (al > 0) { double ll, lh; imul(log(al), log(ah), cl, ch, &ll, &lh); l = exp(ll); hh = lh < 700 ? exp(lh) : INFINITY; }
                else { l = -INFINITY; hh = INFINITY; }
                break;
            case OP_LT: case OP_LE: case OP_GT: case OP_GE: {
                if (o.op == OP_GT || o.op == OP_GE) { double q1 = al, q2 = ah; al = cl; ah = ch; cl = q1; ch = q2; }
                int strict = o.op == OP_LT || o.op == OP_GT;
                int yes = strict ? ah < cl : ah <= cl, no = strict ? al >= ch : al > ch;
                if (yes) l = hh = 1; else if (no) l = hh = 0; else { l = 0; hh = 1; }
                break;
            }
            default: {
                int eq = al == ah && ah == cl && cl == ch, apart = ah < cl || ch < al;
                if (eq) l = hh = 1; else if (apart) l = hh = 0; else { l = 0; hh = 1; }
                if (o.op == OP_NE) { double qq = l; l = 1 - hh; hh = 1 - qq; }
            }
            }
            sl[sp - 1] = l; sh[sp - 1] = hh;
        }
        }
    }
    *lo = sl[0]; *hi = sh[0];
}

// ---- volumes ----
__device__ __forceinline__ double vol_c(const DM& d, int k, int c, double t) {
    int kind = d.ckind[c];
    double tb = d.tb[(size_t)c * d.K + k];
    return kind == 1 ? d.csize[c] * exp(d.crate[c] * (t - tb)) : kind == 2 ? d.csize[c] + d.crate[c] * (t - tb) : d.csize[c];
}
__device__ __forceinline__ double tau_c(const DM& d, int c, double v) {
    return d.ckind[c] == 1 ? log(v / d.csize[c]) / d.crate[c] : (v - d.csize[c]) / d.crate[c];
}
__device__ __forceinline__ void set_vol(const DM& d, int k, Thr& h, double t) {
    for (int c = 0; c < d.NC; ++c) h.V[c] = vol_c(d, k, c, t);
}
__device__ __forceinline__ void range_vol(const DM& d, int k, Thr& h, double t1, double t2) {
    for (int c = 0; c < d.NC; ++c) {
        double v1 = vol_c(d, k, c, t1), v2 = vol_c(d, k, c, t2);
        h.vl[c] = fmin(v1, v2); h.vh[c] = fmax(v1, v2);
    }
}

// ---- propensities ----
__device__ __forceinline__ double cnt_prod(const DM& d, int k, int j) {
    double a = __ldg(d.c + j);
    const int q1 = __ldg(d.re_off + j + 1);
    for (int q = __ldg(d.re_off + j); q < q1; ++q) {
        double v = X(__ldg(d.re_s + q)); int n = __ldg(d.re_n + q);
        if (n == 1) a *= v;
        else if (n == 2) a *= v * (v - 1) * 0.5;
        else { double b = 1; for (int u = 0; u < n; ++u) b *= (v - u) / (u + 1); a *= v < n ? 0 : b; }
    }
    return a > 0 ? a : 0;
}
// the propensity at time t (h.V must hold the volumes at t)
__device__ double prop(const DM& d, int k, int j, Thr& h, double t) {
    if (__ldg(d.isprog + j)) { double a = peval(d, k, d.rprog[j], h.V, t, h, false); return a > 0 ? a : 0; }
    double a = cnt_prod(d, k, j);
    const int q1 = __ldg(d.sc_off + j + 1);
    for (int q = __ldg(d.sc_off + j); q < q1; ++q)
        a *= pow(d.sc_k[q] ? PP(d.sc_i[q]) : h.V[d.sc_i[q]], d.sc_e[q]);
    return a;
}
// the stored value: the exact propensity, or (vt) its upper bound over the window [wst, wend] (h.vl/h.vh set)
__device__ double stored(const DM& d, int k, int j, Thr& h, double t, double ws, double we, int* bad) {
    if (d.split_on && __ldg(d.ishop + j)) return 0;     // a hop: done by the diffusion stage
    if (!__ldg(d.vt + j)) return prop(d, k, j, h, t);
    if (d.isprog[j]) {
        double l, hh;
        ieval(d, k, d.rprog[j], h.vl, h.vh, ws, we, h, &l, &hh);
        if (!(hh < INFINITY)) { *bad = 1; return 0; }
        return hh > 0 ? hh : 0;
    }
    double a = cnt_prod(d, k, j);
    for (int q = d.sc_off[j]; q < d.sc_off[j + 1]; ++q) {
        if (d.sc_k[q]) { a *= pow(PP(d.sc_i[q]), d.sc_e[q]); continue; }
        double f1 = pow(h.vl[d.sc_i[q]], d.sc_e[q]), f2 = pow(h.vh[d.sc_i[q]], d.sc_e[q]);
        a *= fmax(f1, f2);
    }
    return a;
}

// ---- events ----
__device__ void fire_ev(const DM& d, int k, int e, double t, Thr& h) {
    set_vol(d, k, h, t);
    double val[MAXA];
    int a0 = d.a_off[e], a1 = d.a_off[e + 1];
    for (int a = a0; a < a1; ++a) val[a - a0] = peval(d, k, d.aprog[a], h.V, t, h, true);
    for (int a = a0; a < a1; ++a) {
        double v = val[a - a0];
        if (d.a_t[a] == 0) {
            int i = d.a_i[a];
            if (d.freesp[i]) X(i) = v;
            else { double q = floor(v + 0.5); X(i) = q > 0 ? q : 0; }
        } else PP(d.a_i[a]) = v;
    }
    d.mev[k]++;
}
// fires state events whose trigger turned true, in cascade; 1 if any did
__device__ int check_state(const DM& d, int k, double t, Thr& h) {
    int any = 0;
    for (int round = 0; round < 1000; ++round) {
        int fired = 0;
        for (int q = 0; q < d.NSE; ++q) {
            int e = d.sev[q];
            char* ep = &d.evp[(size_t)e * d.K + k];
            set_vol(d, k, h, t);
            char cur = peval(d, k, d.etrig[e], h.V, t, h, false) != 0;
            if (cur && !*ep) {
                fire_ev(d, k, e, t, h); fired = any = 1; set_vol(d, k, h, t);
                cur = peval(d, k, d.etrig[e], h.V, t, h, false) != 0;
            }
            *ep = cur;
        }
        if (!fired) break;
    }
    return any;
}
// earliest time in (a, b] where the trigger's truth differs from cur, the state fixed (INFINITY if none)
__device__ double first_change(const DM& d, int k, Prog p, int cur, double a, double b, Thr& h) {
    double sa[CSTACK], sb[CSTACK];
    int top = 1, budget = 4000;
    sa[0] = a; sb[0] = b;
    while (top && budget-- > 0) {
        --top;
        double lo = sa[top], hi = sb[top], l, hh;
        range_vol(d, k, h, lo, hi);
        ieval(d, k, p, h.vl, h.vh, lo, hi, h, &l, &hh);
        if (cur ? itrue(l, hh) : ifalse(l, hh)) continue;
        if (hi - lo <= TOL * fmax(1.0, fabs(hi)) || top > CSTACK - 3) {
            set_vol(d, k, h, hi);
            if ((peval(d, k, p, h.V, hi, h, false) != 0) != cur) return hi;
            continue;
        }
        double mid = 0.5 * (lo + hi);
        sa[top] = mid; sb[top++] = hi;
        sa[top] = lo; sb[top++] = mid;
    }
    if (budget <= 0) { set_vol(d, k, h, b); if ((peval(d, k, p, h.V, b, h, false) != 0) != cur) return b; }
    return INFINITY;
}
__device__ double crossing(const DM& d, int k, double a, double b, Thr& h) {
    double best = INFINITY;
    for (int q = 0; q < d.NSE; ++q) {
        int e = d.sev[q];
        if (!d.econt[e]) continue;
        double tx = first_change(d, k, d.etrig[e], d.evp[(size_t)e * d.K + k], a, fmin(b, best), h);
        if (tx < best) best = tx;
    }
    return best;
}

// division of compartment c: binomial partition (popcounts of random bits: exact), kept species stay
__device__ void divide(const DM& d, int k, int c, double t, Thr& h) {
    for (int i = 0; i < d.N; ++i) {
        if (d.scomp[i] != c || d.part[i]) continue;
        long long n = (long long)floor(X(i) + 0.5), m = 0;
        for (; n >= 32; n -= 32) m += __popc(curand(&h.st));
        if (n > 0) m += __popc(curand(&h.st) & ((1u << n) - 1));
        X(i) = (double)m;
    }
    double tb = t - tau_c(d, c, d.creset[c]);
    d.tb[(size_t)c * d.K + k] = tb;
    d.tdiv[(size_t)c * d.K + k] = tb + tau_c(d, c, d.cat[c]);
    d.ndiv[k]++;
}

__device__ void record(const DM& d, int k, int g, double t, Thr& h) {
    int KV = d.N + d.NO;
    double* r = d.rec + (size_t)g * KV * d.K + k;
    for (int i = 0; i < d.N; ++i) r[(size_t)i * d.K] = X(i);
    if (d.NO) {
#ifndef SSA_IR_ODE
        set_vol(d, k, h, t);
#endif
        for (int o = 0; o < d.NO; ++o) r[(size_t)(d.N + o) * d.K] = peval(d, k, d.obs[o], h.V, t, h, false);
    }
}

#ifndef SSA_IR_ODE
// recompute every stored value over the window [ws, we]; returns their sum
__device__ double all_stored(const DM& d, int k, Thr& h, double t, double ws, double we, int* bad) {
    set_vol(d, k, h, t);
    range_vol(d, k, h, ws, we);
    double s = 0;
    if (!d.grp) {
        for (int j = 0; j < d.M; ++j) { double v = stored(d, k, j, h, t, ws, we, bad); AA(j) = v; s += v; }
        return s;
    }
    for (int g0 = 0; g0 < d.M; g0 += GS) {
        double gs = 0;
        for (int j = g0; j < min(g0 + GS, d.M); ++j) { double v = stored(d, k, j, h, t, ws, we, bad); AA(j) = v; gs += v; }
        GG(g0 / GS) = gs; s += gs;
    }
    return s;
}

// ---- W6: diffusion by operator splitting (as study/hybrid.c MODE 3 and study/spatial_os.c) ----
// Absolute cuts dt/2^levels, ..., dt. Reconstruct from the simulation clock so
// an intervening observation, event or kernel relaunch cannot restart the prefix.
__device__ double startup_stop(const DM& d, double t, double stop) {
    if (d.split_levels && t < d.sdt) {
        double cut = ldexp(d.sdt, -d.split_levels);
        while (cut <= t) cut *= 2.0;
        return fmin(stop, cut);
    }
    return stop;
}

#define DXX(i) d.dx[(size_t)(i) * d.K + k]
struct SCnt { unsigned long long hops, draws, nrm, events; };
__device__ double binom_s(SCnt& c, Thr& h, double n, double p) {
    // study/spatial_os.c's binomial (Bernoulli trials to n = 32, inversion to a mean of 40, then a normal
    // approximation), in single precision: consumer GPUs run double at 1/64 of the float rate, and this is the
    // splitting engines' inner loop. The probabilities carry ~1e-6 relative rounding, far below the splitting
    // error; the counts and the propensities stay double.
    if (n <= 0 || p <= 0) return 0;
    if (p >= 1) return n;
    c.draws++;
    const float pf = (float)p;
    if (n <= 32) { int kk = 0; for (int i = 0; i < (int)n; ++i) kk += curand_uniform(&h.st) < pf; return kk; }
    int flip = p > 0.5; float q = flip ? 1.0f - pf : pf, nf = (float)n, mu = nf * q;
    double kk;
    if (mu <= 40.0f) {
        float r = q / (1.0f - q), pk = __expf(nf * log1pf(-q)), sm = pk, u = curand_uniform(&h.st);
        int j = 0;
        while (u > sm && j < n) { pk *= r * (nf - j) / (float)(j + 1); j++; sm += pk; }
        kk = j;
    } else {
        c.nrm++;
        float2 z = curand_normal2(&h.st);
        kk = floor((double)mu + (double)z.x * sqrt((double)mu * (1.0 - q)) + 0.5);
        kk = fmin(fmax(kk, 0.0), n);
    }
    return flip ? n - kk : kk;
}
// the leavers of hop group g over time hh (h.V at the time), split among its links; atom: add with atomics
template <bool atom> __device__ void diffuse_group(const DM& d, int k, Thr& h, int g, double hh, SCnt& c) {
    const int s = __ldg(d.hsrc + g), q0 = __ldg(d.hs_off + g), q1 = __ldg(d.hs_off + g + 1);
    double n = floor(X(s) + 0.5);
    if (n <= 0) return;
    double q[16], Q = 0;
    for (int u = q0; u < q1; ++u) {
        int j = __ldg(d.hs + u);
        double kr = __ldg(d.c + j);
        for (int z = d.sc_off[j]; z < d.sc_off[j + 1]; ++z) kr *= pow(d.sc_k[z] ? PP(d.sc_i[z]) : h.V[d.sc_i[z]], d.sc_e[z]);
        q[u - q0] = -expm1(-kr * hh); Q += q[u - q0];
    }
    if (Q > 1) { for (int u = 0; u < q1 - q0; ++u) q[u] /= Q; Q = 1; }
    double L = binom_s(c, h, n, Q), rem = Q;
    if (atom) atomicAdd(&DXX(s), -L); else DXX(s) -= L;
    c.hops += (unsigned long long)L;
    for (int u = q0; u < q1 && L > 0; ++u) {
        int j = __ldg(d.hs + u), o = d.net_off[j];
        double kk = u == q1 - 1 ? L : binom_s(c, h, L, fmin(1.0, q[u - q0] / rem));
        int dst = d.net_d[o] > 0 ? d.net_s[o] : d.net_s[o + 1];
        if (atom) atomicAdd(&DXX(dst), kk); else DXX(dst) += kk;
        L -= kk; rem -= q[u - q0];
    }
}
__device__ void diffuse(const DM& d, int k, Thr& h, double t, double hh) {
    if (hh <= 0) return;
    for (int i = 0; i < d.N; ++i) DXX(i) = 0;
    set_vol(d, k, h, t);
    SCnt c{0, 0, 0, 0};
    for (int g = 0; g < d.nhs; ++g) diffuse_group<false>(d, k, h, g, hh, c);
    for (int i = 0; i < d.N; ++i) X(i) += DXX(i);
    d.hops[k] += c.hops; d.draws[k] += c.draws; d.nrm[k] += c.nrm;
}

__global__ void k_init(DM d, unsigned long long seed, int first) {
    int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= d.K) return;
    Thr h;
    curand_init(seed, (unsigned long long)(first + k), 0, &h.st);
    for (int i = 0; i < d.N; ++i) X(i) = d.x0[i];
    for (int p = 0; p < d.NP; ++p) PP(p) = d.P0[p];
    for (int c = 0; c < d.NC; ++c) {
        d.tb[(size_t)c * d.K + k] = 0;
        d.tdiv[(size_t)c * d.K + k] = d.cat[c] > 0 ? tau_c(d, c, d.cat[c]) : INFINITY;
    }
    for (int e = 0; e < d.NE; ++e) d.evp[(size_t)e * d.K + k] = (char)d.einit[e];
    d.fired[k] = d.cand[k] = d.mev[k] = d.ndiv[k] = d.nwin[k] = 0;
    if (d.NSE) check_state(d, k, 0, h);
    int gi = 0;
    while (gi < d.G && d.grid[gi] <= 0) record(d, k, gi++, 0, h);
    d.gi[k] = gi; d.ti[k] = 0; d.t[k] = 0; d.done[k] = 0;
    d.wst[k] = 0; d.wend[k] = -1;          // no window yet: the first step opens one and computes every value
    d.A[k] = 0;
    if (d.split_on) { d.ns[k] = 0; d.nspl[k] = 0; d.hcur[k] = 0; d.hops[k] = d.draws[k] = d.nrm[k] = 0; }
    if (d.tau_on) { d.xleft[k] = 0; d.xend[k] = 0; d.leaps[k] = d.retries[k] = 0; }
    d.rng[k] = h.st;
}

__global__ void k_run(DM d, int max_iter, int* n_active, int* n_bad) {
    int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= d.K || d.done[k]) return;
    Thr h;
    h.st = d.rng[k];
    double t = d.t[k], A = d.A[k], ws = d.wst[k], we = d.wend[k];
    int gi = d.gi[k], ti = d.ti[k], finished = 0, bad = 0;
    unsigned long long fired = d.fired[k], cand = d.cand[k];
    const double T = d.T;
    double nspl = d.split_on ? d.nspl[k] : INFINITY, hcur = d.split_on ? d.hcur[k] : 0;
    for (int it = 0; it < max_iter; ++it) {
        // 0. a split step boundary (as study/hybrid.c MODE 3): the previous step's second diffusion half, then (in 1.)
        //    divisions, events and records, then the next step's first half; values afresh
        int atb = 0;
        if (t >= nspl) {
            if (hcur > 0) diffuse(d, k, h, t, 0.5 * hcur);
            if (d.NSE) check_state(d, k, t, h);
            atb = 1; nspl = INFINITY; we = t;
        }
        // 1. at the window's end (every window ends at or before the next grid time, time event and division, so
        //    those fall due only here; a state event that fired also ends the window): what happens at t, then a
        //    new window with every value afresh
        if (t >= we) {
            int hard = 0;
            for (int c = 0; c < d.NC; ++c) if (t >= d.tdiv[(size_t)c * d.K + k]) { divide(d, k, c, t, h); hard = 1; }
            while (ti < d.NTE && d.et[d.tev[ti]] <= t && t < T) { fire_ev(d, k, d.tev[ti++], t, h); hard = 1; }
            if (hard && d.NSE) check_state(d, k, t, h);
            while (gi < d.G - 1 && d.grid[gi] <= t) record(d, k, gi++, t, h);
            double tnext = T;                                  // the next grid time, time event or division
            if (gi < d.G - 1) tnext = fmin(tnext, d.grid[gi]);
            if (ti < d.NTE) tnext = fmin(tnext, d.et[d.tev[ti]]);
            for (int c = 0; c < d.NC; ++c) tnext = fmin(tnext, d.tdiv[(size_t)c * d.K + k]);
            tnext = startup_stop(d, t, tnext);
            if (atb) {
                if (t < T) {
                    hcur = fmin(d.sdt, tnext - t); nspl = tnext - t <= d.sdt ? tnext : t + hcur;
                    diffuse(d, k, h, t, 0.5 * hcur);
                    if (d.NSE) check_state(d, k, t, h);
                } else hcur = 0;
            }
            ws = t; we = tnext;
            if (d.tdep) we = fmin(we, t + d.twin * T);
            for (int c = 0; c < d.NC; ++c) {
                if (!d.ckind[c]) continue;
                double dt = d.ckind[c] == 1 ? log1p(d.dv) / fabs(d.crate[c]) : d.dv * vol_c(d, k, c, t) / fabs(d.crate[c]);
                we = fmin(we, t + dt);
            }
            if (we <= ws) we = fmin(T, ws + 1e-12 * fmax(1.0, T));
            A = all_stored(d, k, h, t, ws, we, &bad);
            d.nwin[k]++;
        }
        // 2. the next candidate
        double tc = A > 0 ? t - log(unif(h)) / A : INFINITY;
        double nb = nspl < T ? fmin(we, nspl) : we;
        double tstop = fmin(fmin(tc, nb), T);
        if (d.nct) {                                             // a trigger reading t or V may change first
            double tx = crossing(d, k, t, tstop, h);
            if (tx < INFINITY) {
                t = tx;
                if (check_state(d, k, t, h)) we = t;             // values afresh (new window) at the next step
                continue;
            }
        }
        t = tstop;
        if (tstop >= T && tc >= T) { finished = 1; break; }
        if (tc > nb) continue;                                   // window end, grid time, event or division first
        cand++;
        double target = unif(h) * A, s = 0;
        int j = d.M - 1;
        int j0 = 0, j1 = d.M;
        if (d.grp) {
            const int ng = (d.M + GS - 1) / GS;
            int g = ng - 1;
            for (int q = 0; q < ng; ++q) { double gs = GG(q); if (s + gs > target) { g = q; break; } s += gs; }
            j0 = g * GS; j1 = min(j0 + GS, d.M);
        }
        j = j1 - 1;
        for (int q = j0; q < j1; ++q) { s += AA(q); if (s > target) { j = q; break; } }
        while (j > j0 && AA(j) == 0) --j;                        // rounding at the end of the scan
        if (AA(j) == 0) { while (j > 0 && AA(j) == 0) --j; }
        if (__ldg(d.vt + j)) {
            set_vol(d, k, h, t);
            if (unif(h) * AA(j) > prop(d, k, j, h, t)) continue;  // thinned
        }
        // 3. fire reaction j
        for (int q = __ldg(d.net_off + j), q1 = __ldg(d.net_off + j + 1); q < q1; ++q) {
            const int sp = __ldg(d.net_s + q);
            double v = X(sp) + __ldg(d.net_d + q);
            X(sp) = v > 0 ? v : 0;
        }
        ++fired;
        if (d.NSE && check_state(d, k, t, h)) { we = t; continue; }
        if ((fired & (RESYNC - 1)) == 0) { A = all_stored(d, k, h, t, ws, we, &bad); continue; }
        set_vol(d, k, h, t);
        range_vol(d, k, h, ws, we);
        for (int q = __ldg(d.rdep_off + j), q1 = __ldg(d.rdep_off + j + 1); q < q1; ++q) {
            int r = __ldg(d.rdep + q);
            double v = stored(d, k, r, h, t, ws, we, &bad);
            A += v - AA(r);
            if (d.grp) GG(r / GS) += v - AA(r);
            AA(r) = v;
        }
        if (A < 0) A = 0;
    }
    if (finished) {
        if (d.split_on && hcur > 0 && nspl <= T) { diffuse(d, k, h, T, 0.5 * hcur); hcur = 0; }
        while (ti < d.NTE && d.et[d.tev[ti]] <= T) fire_ev(d, k, d.tev[ti++], T, h);
        while (gi < d.G) record(d, k, gi++, T, h);
        d.done[k] = 1;
    } else atomicAdd(n_active, 1);
    if (bad) atomicAdd(n_bad, 1);
    d.rng[k] = h.st; d.t[k] = t; d.A[k] = A; d.wst[k] = ws; d.wend[k] = we;
    d.gi[k] = gi; d.ti[k] = ti; d.fired[k] = fired; d.cand[k] = cand;
    if (d.split_on) { d.nspl[k] = nspl; d.hcur[k] = hcur; }
}

// ---- W6: voxel-parallel operator splitting: one block per trajectory, its threads over the voxels. The same
// schedule as k_run's split mode (and study/hybrid.c MODE 3); within a step every voxel's reactions run on their own
// (the direct method with thinning over the step), which is what splitting allows. For lattices whose reactions
// each stay in one voxel and with no state events (the host checks); others use k_run. ----
#define VMAXR 64
__device__ void vox_diffuse(const DM& d, int k, Thr& h, double t, double hh, SCnt& c) {
    const int tid = threadIdx.x, BS = blockDim.x;
    for (int i = tid; i < d.N; i += BS) DXX(i) = 0;
    __syncthreads();
    set_vol(d, k, h, t);
    for (int v = tid; v < d.nvox; v += BS)
        for (int q = __ldg(d.gv_off + v), q1 = __ldg(d.gv_off + v + 1); q < q1; ++q) diffuse_group<true>(d, k, h, __ldg(d.gv + q), hh, c);
    __syncthreads();
    for (int i = tid; i < d.N; i += BS) X(i) += DXX(i);
    __syncthreads();
}
__device__ void vox_react(const DM& d, int k, Thr& h, double t0, double t1, SCnt& c, int* bad) {
    double a[VMAXR];
    for (int v = threadIdx.x; v < d.nvox; v += blockDim.x) {
        const int r0 = __ldg(d.rv_off + v), r1 = __ldg(d.rv_off + v + 1);
        if (r0 == r1) continue;
        double tt = t0;
        set_vol(d, k, h, t0);
        range_vol(d, k, h, t0, t1);
        for (;;) {
            double B = 0;
            for (int q = r0; q < r1; ++q) { double x = stored(d, k, __ldg(d.rv + q), h, tt, t0, t1, bad); a[q - r0] = x; B += x; }
            if (!(B > 0)) break;
            tt -= log(unif(h)) / B;
            if (tt >= t1) break;
            double r = unif(h) * B, acc = 0;
            int q = r1 - 1;
            for (int u = r0; u < r1; ++u) { acc += a[u - r0]; if (acc > r) { q = u; break; } }
            while (q > r0 && a[q - r0] == 0) --q;
            const int j = __ldg(d.rv + q);
            if (__ldg(d.vt + j)) { set_vol(d, k, h, tt); if (unif(h) * a[q - r0] > prop(d, k, j, h, tt)) continue; }
            for (int z = __ldg(d.net_off + j), z1 = __ldg(d.net_off + j + 1); z < z1; ++z) {
                const int sp = __ldg(d.net_s + z);
                double x = X(sp) + __ldg(d.net_d + z);
                X(sp) = x > 0 ? x : 0;
            }
            c.events++;
        }
    }
}
__global__ void k_vox_init(DM d, unsigned long long seed, int first) {
    int k = blockIdx.x;
    if (k >= d.K) return;
    curand_init(seed ^ 0x5EED5EEDULL, (unsigned long long)(first + k) * blockDim.x + threadIdx.x, 0, &d.rngv[(size_t)k * blockDim.x + threadIdx.x]);
}
__global__ void k_vox(DM d, int max_steps, int* n_active, int* n_bad) {
    const int k = blockIdx.x, tid = threadIdx.x, BS = blockDim.x;
    if (k >= d.K || d.done[k]) return;                  // the same for every thread of the block
    __shared__ double st, sh, stn;
    __shared__ int sgi, sti, sfin, sbad;
    Thr h;
    h.st = d.rngv[(size_t)k * BS + tid];
    SCnt c{0, 0, 0, 0};
    int bad = 0;
    if (tid == 0) { st = d.t[k]; sh = d.hcur[k]; sgi = d.gi[k]; sti = d.ti[k]; sfin = 0; sbad = 0; }
    __syncthreads();
    const double T = d.T;
    for (int it = 0; it < max_steps; ++it) {
        const double t = st, hc = sh;
        if (hc > 0) vox_diffuse(d, k, h, t, 0.5 * hc, c);       // the previous step's second half
        if (tid == 0) {                                          // divisions, time events, records; the next step
            int gi = sgi, ti = sti;
            for (int q = 0; q < d.NC; ++q) if (t >= d.tdiv[(size_t)q * d.K + k] && t < T) divide(d, k, q, t, h);
            while (ti < d.NTE && d.et[d.tev[ti]] <= t && t < T) fire_ev(d, k, d.tev[ti++], t, h);
            while (gi < d.G - 1 && d.grid[gi] <= t) record(d, k, gi++, t, h);
            if (t >= T) {
                while (ti < d.NTE && d.et[d.tev[ti]] <= T) fire_ev(d, k, d.tev[ti++], T, h);
                while (gi < d.G) record(d, k, gi++, T, h);
                sfin = 1; d.done[k] = 1; sh = 0;
            } else {
                double tnext = T;
                if (gi < d.G - 1) tnext = fmin(tnext, d.grid[gi]);
                if (ti < d.NTE) tnext = fmin(tnext, d.et[d.tev[ti]]);
                for (int q = 0; q < d.NC; ++q) tnext = fmin(tnext, d.tdiv[(size_t)q * d.K + k]);
                tnext = startup_stop(d, t, tnext);
                sh = fmin(d.sdt, tnext - t);
                stn = tnext - t <= d.sdt ? tnext : t + sh;
            }
            sgi = gi; sti = ti;
        }
        __syncthreads();
        if (sfin) break;
        const double h2 = sh, t1 = stn;
        vox_diffuse(d, k, h, t, 0.5 * h2, c);                   // this step's first half
        vox_react(d, k, h, t, t1, c, &bad);
        __syncthreads();
        if (tid == 0) st = t1;
        __syncthreads();
    }
    d.rngv[(size_t)k * BS + tid] = h.st;
    if (c.hops) atomicAdd(&d.hops[k], c.hops);
    if (c.draws) atomicAdd(&d.draws[k], c.draws);
    if (c.nrm) atomicAdd(&d.nrm[k], c.nrm);
    if (c.events) atomicAdd(&d.fired[k], c.events);
    if (bad) atomicOr(&sbad, 1);
    __syncthreads();
    if (tid == 0) {
        d.t[k] = st; d.hcur[k] = sh; d.gi[k] = sgi; d.ti[k] = sti;
        if (!sfin) atomicAdd(n_active, 1);
        if (sbad) atomicAdd(n_bad, 1);
    }
}

// ---- W6: adaptive explicit tau-leaping on the IR (study/hybrid.c MODE 2, line for line; Cao, Gillespie,
// Petzold 2006): g_i for mass action of any order and finite-difference elasticities for programs; tau capped by
// eps relative volume change, T * twin for laws that read t, the next grid time, time event or division, and a
// continuous trigger's crossing; critical reactions (< 10 firings left); exact steps (thinned against bounds over
// the step) when tau < 10 / a0, in batches of up to 100; halving on a negative count. ----
#define MU(i) d.tmu[(size_t)(i) * d.K + k]
#define SG(i) d.tsg[(size_t)(i) * d.K + k]
#define GSI(i) d.tgs[(size_t)(i) * d.K + k]
#define XN(i) d.txn[(size_t)(i) * d.K + k]
#define CR(j) d.tcrit[(size_t)(j) * d.K + k]
__global__ void k_tau(DM d, int max_iter, int* n_active, int* n_bad) {
    int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= d.K || d.done[k]) return;
    Thr h;
    h.st = d.rng[k];
    double t = d.t[k], xend = d.xend[k];
    int gi = d.gi[k], ti = d.ti[k], xleft = d.xleft[k], finished = 0, bad = 0;
    unsigned long long fired = d.fired[k], cand = d.cand[k], leaps = d.leaps[k], retries = d.retries[k];
    const double T = d.T, EPS = d.eps;
    for (int it = 0; it < max_iter; ++it) {
        if (xleft > 0) {                         // one exact step, thinned against bounds over [t, xend]
            set_vol(d, k, h, t);
            range_vol(d, k, h, t, xend);
            double B = 0;
            for (int q = 0; q < d.M; ++q) B += stored(d, k, q, h, t, t, xend, &bad);
            double dt = B > 0 ? -log(unif(h)) / B : INFINITY;
            if (!(B > 0) || t + dt >= xend) { t = xend; xleft = 0; if (d.NSE) check_state(d, k, t, h); continue; }
            t += dt;
            set_vol(d, k, h, t);
            double a0 = 0;
            for (int q = 0; q < d.M; ++q) { double v = prop(d, k, q, h, t); AA(q) = v; a0 += v; }
            double r = unif(h) * B;
            if (r >= a0) continue;                // thinned: no reaction
            double acc = 0; int j = d.M - 1;
            for (int q = 0; q < d.M; ++q) { acc += AA(q); if (acc > r) { j = q; break; } }
            for (int q = d.net_off[j]; q < d.net_off[j + 1]; ++q) { double v = X(d.net_s[q]) + d.net_d[q]; X(d.net_s[q]) = v > 0 ? v : 0; }
            ++fired; --xleft;
            if (d.NSE && check_state(d, k, t, h)) xleft = 0;
            if (!xleft && d.NSE) check_state(d, k, t, h);
            continue;
        }
        int hard = 0;
        for (int c = 0; c < d.NC; ++c) if (t >= d.tdiv[(size_t)c * d.K + k] && t < T) { divide(d, k, c, t, h); hard = 1; }
        while (ti < d.NTE && d.et[d.tev[ti]] <= t && t < T) { fire_ev(d, k, d.tev[ti++], t, h); hard = 1; }
        if (hard && d.NSE) check_state(d, k, t, h);
        while (gi < d.G - 1 && d.grid[gi] <= t) record(d, k, gi++, t, h);
        if (t >= T) { finished = 1; break; }
        double tnext = T;
        if (gi < d.G - 1) tnext = fmin(tnext, d.grid[gi]);
        if (ti < d.NTE) tnext = fmin(tnext, d.et[d.tev[ti]]);
        for (int c = 0; c < d.NC; ++c) tnext = fmin(tnext, d.tdiv[(size_t)c * d.K + k]);
        double cap = tnext - t;
        if (d.tdep) cap = fmin(cap, d.twin * T);
        set_vol(d, k, h, t);
        for (int c = 0; c < d.NC; ++c)
            if (d.ckind[c]) cap = fmin(cap, d.ckind[c] == 1 ? log1p(EPS) / fabs(d.crate[c]) : EPS * h.V[c] / fabs(d.crate[c]));
        if (d.nct) { double tx = crossing(d, k, t, t + cap, h); if (tx < INFINITY) cap = tx - t; set_vol(d, k, h, t); }
        double a0 = 0;
        for (int j = 0; j < d.M; ++j) { double v = prop(d, k, j, h, t); AA(j) = v; a0 += v; }
        if (a0 <= 0) { t += cap; if (d.NSE) check_state(d, k, t, h); continue; }
        double tau1 = INFINITY, lam = 0;
        if (EPS > 0) {
            for (int i = 0; i < d.N; ++i) { MU(i) = 0; SG(i) = 0; GSI(i) = 1; }
            for (int j = 0; j < d.M; ++j) {
                CR(j) = 0;
                double aj = AA(j);
                if (aj <= 0) continue;
                double L = INFINITY;
                for (int q = d.net_off[j]; q < d.net_off[j + 1]; ++q) if (d.net_d[q] < 0) L = fmin(L, floor(X(d.net_s[q]) / -d.net_d[q]));
                if (L < 10) { CR(j) = 1; continue; }
                for (int q = d.net_off[j]; q < d.net_off[j + 1]; ++q) { double dd = d.net_d[q]; MU(d.net_s[q]) += dd * aj; SG(d.net_s[q]) += dd * dd * aj; }
                if (!d.isprog[j]) {
                    int ord = 0;
                    for (int q = d.re_off[j]; q < d.re_off[j + 1]; ++q) ord += d.re_n[q];
                    for (int q = d.re_off[j]; q < d.re_off[j + 1]; ++q) {
                        int sp = d.re_s[q], kk = d.re_n[q]; double xv = X(sp);
                        if (xv <= 0) continue;
                        double gv = ord * (1 + (kk - 1) / fmax(xv - kk + 1, 1.0));
                        lam = fmax(lam, aj * kk / xv);
                        if (gv > GSI(sp)) GSI(sp) = gv;
                    }
                } else {
                    Prog pr = d.rprog[j];
                    for (int z = 0; z < pr.n; ++z) {
                        const Op o = d.ops[pr.off + z];
                        if (o.op != OP_N) continue;
                        int sp = o.i; double xv = X(sp);
                        if (xv <= 0) continue;
                        double hd = fmax(EPS * xv, 1.0), ap, am;
                        X(sp) = xv + hd; ap = prop(d, k, j, h, t);
                        X(sp) = fmax(xv - hd, 0.0); am = prop(d, k, j, h, t);
                        X(sp) = xv;
                        double gv = fmax(fabs(ap - aj), fabs(am - aj)) / aj * xv / hd;
                        lam = fmax(lam, aj / xv);
                        if (gv > GSI(sp)) GSI(sp) = gv;
                    }
                }
            }
            for (int i = 0; i < d.N; ++i) {
                double mu = MU(i), sg = SG(i);
                if (mu == 0 && sg == 0) continue;
                double b = fmax(EPS * X(i) / GSI(i), 1.0);
                if (mu != 0) tau1 = fmin(tau1, b / fabs(mu));
                if (sg != 0) tau1 = fmin(tau1, b * b / sg);
            }
            if (d.stab > 0 && lam > 0 && tau1 > d.stab / lam) tau1 = d.stab / lam;
        }
        if (EPS <= 0 || tau1 < 10 / a0) { xleft = EPS <= 0 ? 1 : 100; xend = t + cap; continue; }
        double a0c = 0;
        for (int j = 0; j < d.M; ++j) if (CR(j)) a0c += AA(j);
        for (int tries = 0; tries < 200; ++tries) {           // leap, halving tau' until no count goes negative
            double tau2 = a0c > 0 ? -log(unif(h)) / a0c : INFINITY, tau;
            int jc = -1;
            if (tau1 < tau2) tau = tau1;
            else {
                tau = tau2;
                double r = unif(h) * a0c, acc = 0;
                for (int j = 0; j < d.M; ++j) if (CR(j)) { acc += AA(j); if (acc > r) { jc = j; break; } }
            }
            if (tau >= cap) { tau = cap; jc = -1; }
            for (int i = 0; i < d.N; ++i) XN(i) = X(i);
            if (d.win) set_vol(d, k, h, t + 0.5 * tau);
            for (int j = 0; j < d.M; ++j) {
                double kk = 0, aj = AA(j);
                if (d.vt[j] && !CR(j) && aj > 0) aj = prop(d, k, j, h, t + 0.5 * tau);
                if (!CR(j) && aj > 0) { kk = pois_d(h, aj * tau); cand++; }
                else if (j == jc) kk = 1;
                if (kk) for (int q = d.net_off[j]; q < d.net_off[j + 1]; ++q) XN(d.net_s[q]) += kk * d.net_d[q];
            }
            int neg = 0;
            for (int i = 0; i < d.N; ++i) if (XN(i) < 0) { neg = 1; break; }
            if (neg) { retries++; tau1 *= 0.5; continue; }
            for (int i = 0; i < d.N; ++i) X(i) = XN(i);
            t += tau; leaps++;
            break;
        }
        if (d.NSE) check_state(d, k, t, h);
    }
    if (finished) {
        while (ti < d.NTE && d.et[d.tev[ti]] <= T) fire_ev(d, k, d.tev[ti++], T, h);
        while (gi < d.G) record(d, k, gi++, T, h);
        d.done[k] = 1;
    } else atomicAdd(n_active, 1);
    if (bad) atomicAdd(n_bad, 1);
    d.rng[k] = h.st; d.t[k] = t; d.xend[k] = xend; d.xleft[k] = xleft;
    d.gi[k] = gi; d.ti[k] = ti; d.fired[k] = fired; d.cand[k] = cand; d.leaps[k] = leaps; d.retries[k] = retries;
}

#endif
template <class T> static T* up(const std::vector<T>& v) {
    T* p; CK(cudaMalloc(&p, sizeof(T) * std::max<size_t>(v.size(), 1)));
    if (!v.empty()) CK(cudaMemcpy(p, v.data(), sizeof(T) * v.size(), cudaMemcpyHostToDevice));
    return p;
}
template <class T> static T* alloc(size_t n) { T* p; CK(cudaMalloc(&p, sizeof(T) * std::max<size_t>(n, 1))); return p; }

#ifdef SSA_IR_ODE
#include "ssa_ode.cuh"
#else
static int ensemble(DM& d, const cudaDeviceProp& device, int VBS, long long B, long long NT,
                    unsigned long long seed, int* n_active, int* n_bad);

int main(int argc, char** argv) {
#ifdef SSA_IR_WORKER
    if (argc != 3 || getenv("SSA_IR_SPLIT") || getenv("SSA_IR_TAU"))
        die("expected MODEL.txt T_END in exact mode");
#else
    if (argc < 4) { fprintf(stderr, "usage: %s MODEL.txt T_END N_TRAJ [SEED] [BATCH]\n", argv[0]); return 2; }
#endif
    HModel m = load(argv[1]);
    double T = atof(argv[2]);
    if (fabs(m.grid[m.G - 1] - T) > 1e-9 * std::max(1.0, T)) die("the output grid must end at T");
    const int KV = m.N + m.NO, GK = m.G * KV;
    // trajectories per launch batch: the per-trajectory state and grid record within ~1.5 GB, at most 65536
    size_t per = sizeof(double) * ((size_t)GK + m.N + m.NP + m.M + 2 * m.NC + 4) + m.NE + 64 + sizeof(curandStatePhilox4_32_10_t);
#ifdef SSA_IR_WORKER
    // Bound the allocation held between calls. Larger requests tile through
    // the same storage with the global trajectory index as Philox subsequence.
    long long B = std::max<long long>(1, std::min<long long>((256LL << 20) / (per + 96), 65536));
#else
    long long NT = atoll(argv[3]);
    unsigned long long seed = argc > 4 ? strtoull(argv[4], nullptr, 10) : 12345ULL;
    long long B = argc > 5 ? atoll(argv[5]) : std::min<long long>(65536, (long long)(1.5e9 / per));
    B = std::max<long long>(1, std::min<long long>(B, NT));
#endif

    CK(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
    cudaDeviceProp prop_; CK(cudaGetDeviceProperties(&prop_, 0));
    std::vector<int> tev, sev;
    for (int e = 0; e < m.NE; ++e) (m.ekind[e] == 0 ? tev : sev).push_back(e);
    std::stable_sort(tev.begin(), tev.end(), [&](int a, int b) { return m.et[a] < m.et[b]; });

    DM d{};
    d.N = m.N; d.M = m.M; d.NC = m.NC; d.NP = m.NP; d.NE = m.NE; d.NO = m.NO; d.G = m.G;
    d.NTE = (int)tev.size(); d.NSE = (int)sev.size(); d.nct = m.nct; d.tdep = m.tdep; d.win = m.nvary > 0 || m.tdep;
    d.ndivc = 0; for (int c = 0; c < m.NC; ++c) d.ndivc += m.cat[c] > 0;
    d.T = T; d.twin = getenv("SSA_IR_TWIN") ? atof(getenv("SSA_IR_TWIN")) : 0.01; d.dv = 0.01;
    // W6 modes: SSA_IR_SPLIT=dt (operator splitting of the hops) or SSA_IR_TAU="eps stab" (tau-leaping)
    const char* es = getenv("SSA_IR_SPLIT"); const char* et_ = getenv("SSA_IR_TAU");
    d.split_on = es != nullptr; d.tau_on = et_ != nullptr;
    if (d.split_on && d.tau_on) die("SSA_IR_SPLIT and SSA_IR_TAU together");
    if (d.split_on) {
        d.sdt = atof(es);
        if (!(d.sdt > 0)) die("SSA_IR_SPLIT: the split step must be > 0");
        if (m.hsrc.empty()) die("SSA_IR_SPLIT needs a lattice (a hops line)");
        if (const char* levels = getenv("SSA_IR_SPLIT_LEVELS")) {
            char* end;
            long n = strtol(levels, &end, 10);
            if (end == levels || *end || n < 0 || n > 20)
                die("SSA_IR_SPLIT_LEVELS must be an integer from 0 to 20");
            d.split_levels = (int)n;
        }
        if (!std::isfinite(d.sdt) || T + d.sdt == T || ldexp(d.sdt, -d.split_levels) == 0)
            die("SSA_IR_SPLIT: invalid or unrepresentably small step");
    }
    if (d.tau_on) { d.eps = 0.03; d.stab = 0; sscanf(et_, "%lf %lf", &d.eps, &d.stab); }
    d.nhs = (int)m.hsrc.size();
    d.ishop = up(m.ishop); d.hsrc = up(m.hsrc); d.hs_off = up(m.hs_off); d.hs = up(m.hs);
    // voxel-parallel splitting: every reaction in one voxel, no state events (SSA_IR_VOX=0 turns it off, 2 forces it
    // below 32 voxels)
    int vox = d.split_on && m.nvox > 0 && !(getenv("SSA_IR_VOX") && atoi(getenv("SSA_IR_VOX")) == 0);
    const char* vox_why = !d.split_on ? "" : m.nvox <= 0 ? "no voxels line" : "";
    std::vector<int> sv_off(m.nvox + 1, 0), sv, gv_off(m.nvox + 1, 0), gv, rv_off(m.nvox + 1, 0), rv;
    if (vox && m.NE - (int)std::count(m.ekind.begin(), m.ekind.end(), 0) > 0) { vox = 0; vox_why = "state events"; }
    // fewer voxels than a warp: one thread per trajectory is faster (2^3 gene lattice: 0.15 against 0.35 ms per
    // trajectory, study/w6_check.jsonl)
    if (vox && m.nvox < 32 && !(getenv("SSA_IR_VOX") && atoi(getenv("SSA_IR_VOX")) == 2)) { vox = 0; vox_why = "fewer than 32 voxels"; }
    if (vox) {
        std::vector<std::vector<int>> S(m.nvox), Gv(m.nvox), Rv(m.nvox);
        for (int i = 0; i < m.N; ++i) if (m.svox[i] >= 0) S[m.svox[i]].push_back(i);
        for (int g = 0; g < (int)m.hsrc.size(); ++g) Gv[m.svox[m.hsrc[g]]].push_back(g);
        for (int j = 0; j < m.M && vox; ++j) {
            if (m.ishop[j]) continue;
            int v = -2;
            auto see = [&](int sp) { int w = m.svox[sp]; if (v == -2) v = w; else if (v != w) v = -1; };
            for (int q = m.re_off[j]; q < m.re_off[j + 1]; ++q) see(m.re_s[q]);
            if (m.isprog[j]) for (int z = 0; z < m.rprog[j].n; ++z) { const Op& o = m.ops[m.rprog[j].off + z]; if (o.op == OP_N) see(o.i); }
            for (int q = m.net_off[j]; q < m.net_off[j + 1]; ++q) see(m.net_s[q]);
            if (v < 0) { vox = 0; vox_why = "a reaction spans voxels or reads a well-mixed species"; break; }
            Rv[v].push_back(j);
            if ((int)Rv[v].size() > VMAXR) { vox = 0; vox_why = "more than 64 reactions in one voxel"; }
        }
        for (int v = 0; v < m.nvox; ++v) {
            sv.insert(sv.end(), S[v].begin(), S[v].end()); sv_off[v + 1] = (int)sv.size();
            gv.insert(gv.end(), Gv[v].begin(), Gv[v].end()); gv_off[v + 1] = (int)gv.size();
            rv.insert(rv.end(), Rv[v].begin(), Rv[v].end()); rv_off[v + 1] = (int)rv.size();
        }
    }
    if (d.split_on && !vox) fprintf(stderr, "ssa_ir: split mode per trajectory (%s)\n", vox_why);
    d.nvox = vox ? m.nvox : 0;
    d.sv_off = up(sv_off); d.sv = up(sv); d.gv_off = up(gv_off); d.gv = up(gv); d.rv_off = up(rv_off); d.rv = up(rv);
    const int VBS = std::min(128, std::max(32, (m.nvox + 31) / 32 * 32));
    d.ops = up(m.ops);
    d.x0 = up(m.x0); d.grid = up(m.grid); d.P0 = up(m.P0); d.csize = up(m.csize); d.crate = up(m.crate);
    d.cat = up(m.cat); d.creset = up(m.creset); d.c = up(m.c); d.sc_e = up(m.sc_e); d.et = up(m.et);
    d.scomp = up(m.scomp); d.part = up(m.part); d.ckind = up(m.ckind); d.isprog = up(m.isprog); d.re_off = up(m.re_off);
    d.re_s = up(m.re_s); d.re_n = up(m.re_n); d.sc_off = up(m.sc_off); d.sc_k = up(m.sc_k); d.sc_i = up(m.sc_i);
    d.net_off = up(m.net_off); d.net_s = up(m.net_s); d.net_d = up(m.net_d); d.vt = up(m.vt);
    d.einit = up(m.einit); d.a_off = up(m.a_off); d.a_t = up(m.a_t); d.a_i = up(m.a_i); d.econt = up(m.econt);
    d.tev = up(tev); d.sev = up(sev); d.rdep_off = up(m.rdep_off); d.rdep = up(m.rdep);
    d.rprog = up(m.rprog); d.etrig = up(m.etrig); d.aprog = up(m.aprog); d.obs = up(m.obs);
    d.freesp = up(m.freesp);
    d.x = alloc<double>((size_t)m.N * B); d.P = alloc<double>((size_t)m.NP * B); d.a = alloc<double>((size_t)m.M * B);
    d.grp = m.M > 2 * GS;
    d.gsum = alloc<double>(d.grp ? (size_t)((m.M + GS - 1) / GS) * B : 1);
    d.tb = alloc<double>((size_t)m.NC * B); d.tdiv = alloc<double>((size_t)m.NC * B); d.rec = alloc<double>((size_t)GK * B);
    d.evp = alloc<char>((size_t)m.NE * B);
    d.t = alloc<double>(B); d.A = alloc<double>(B); d.wst = alloc<double>(B); d.wend = alloc<double>(B);
    d.gi = alloc<int>(B); d.ti = alloc<int>(B); d.done = alloc<int>(B);
    d.fired = alloc<unsigned long long>(B); d.cand = alloc<unsigned long long>(B); d.mev = alloc<unsigned long long>(B);
    d.ndiv = alloc<unsigned long long>(B); d.nwin = alloc<unsigned long long>(B);
    d.rng = alloc<curandStatePhilox4_32_10_t>(B);
    d.dx = alloc<double>(d.split_on ? (size_t)m.N * B : 1); d.ns = alloc<int>(B); d.nspl = alloc<double>(B);
    d.hops = alloc<unsigned long long>(B); d.draws = alloc<unsigned long long>(B); d.nrm = alloc<unsigned long long>(B);
    d.leaps = alloc<unsigned long long>(B); d.retries = alloc<unsigned long long>(B);
    d.xleft = alloc<int>(B); d.xend = alloc<double>(B); d.hcur = alloc<double>(B);
    d.rngv = alloc<curandStatePhilox4_32_10_t>(vox ? (size_t)B * VBS : 1);
    size_t tn = d.tau_on ? (size_t)m.N * B : 1;
    d.tmu = alloc<double>(tn); d.tsg = alloc<double>(tn); d.tgs = alloc<double>(tn); d.txn = alloc<double>(tn);
    d.tcrit = alloc<char>(d.tau_on ? (size_t)m.M * B : 1);
    int *n_active, *n_bad;
    CK(cudaMallocManaged(&n_active, sizeof(int))); CK(cudaMallocManaged(&n_bad, sizeof(int)));
#ifdef SSA_IR_WORKER
    puts("@@SSA_IR_WORKER 1");
    fflush(stdout);
    char request[80];
    while (fgets(request, sizeof(request), stdin)) {
        char *end;
        errno = 0;
        long long NT = strtoll(request, &end, 10);
        if (errno || NT < 1 || NT > INT_MAX || *end != ' ' || end[1] < '0' || end[1] > '9')
            die("invalid trajectory count or seed");
        unsigned long long seed = strtoull(end + 1, &end, 10);
        if (errno || *end != '\n') die("invalid seed");
        int status = ensemble(d, prop_, VBS, std::min(B, NT), NT, seed, n_active, n_bad);
        fflush(stdout);
        if (status) return status;
    }
    return 0;
#else
    return ensemble(d, prop_, VBS, B, NT, seed, n_active, n_bad);
#endif
}

// Every call reinitializes all per-trajectory fields via k_init. Only model
// data and allocated device buffers are shared across ensemble requests.
static int ensemble(DM& d, const cudaDeviceProp& prop_, int VBS, long long B, long long NT,
                    unsigned long long seed, int* n_active, int* n_bad) {
    const int KV = d.N + d.NO, GK = d.G * KV, vox = d.nvox != 0;
    *n_bad = 0;

    int MB = mom_batches();
    std::vector<Mom> mom((size_t)MB * GK);
    std::vector<double> sum(d.N, 0), sq(d.N, 0), dev((size_t)GK * B);
    std::vector<unsigned long long> buf(B);
    unsigned long long tot_fired = 0, tot_cand = 0, tot_mev = 0, tot_div = 0, tot_win = 0;
    unsigned long long tot_hops = 0, tot_draws = 0, tot_nrm = 0, tot_leaps = 0, tot_retries = 0;
    long long launches = 0;
    int iters = 256;                 // per launch; adapted so a launch takes 20-200 ms (Windows' watchdog)
    printf("@@ENERGY_START\n"); fflush(stdout);
    auto t0 = std::chrono::steady_clock::now();
    for (long long first = 0; first < NT; first += B) {
        int K = (int)std::min<long long>(B, NT - first);
        d.K = K;
        const int BS = 128, GR = (K + BS - 1) / BS;
        k_init<<<GR, BS>>>(d, seed, (int)first);
        CK(cudaGetLastError()); CK(cudaDeviceSynchronize());
        if (vox) { k_vox_init<<<K, VBS>>>(d, seed, (int)first); CK(cudaGetLastError()); CK(cudaDeviceSynchronize()); }
        do {
            *n_active = 0;
            auto l0 = std::chrono::steady_clock::now();
            if (d.tau_on) k_tau<<<GR, BS>>>(d, iters, n_active, n_bad);
            else if (vox) k_vox<<<K, VBS>>>(d, std::max(1, iters / 64), n_active, n_bad);
            else k_run<<<GR, BS>>>(d, iters, n_active, n_bad);
            CK(cudaGetLastError()); CK(cudaDeviceSynchronize());
            double lt = std::chrono::duration<double>(std::chrono::steady_clock::now() - l0).count();
            if (lt < 0.02 && iters < (1 << 20)) iters *= 2; else if (lt > 0.2 && iters > 16) iters /= 2;
            if (++launches % 200 == 0) fprintf(stderr, "batch at %lld: launch %lld, %d active\n", first, launches, *n_active);
        } while (*n_active > 0);
        // the batch's grid records -> moments (trajectory index k + first, batch (k + first) % MB, as hybrid.c)
        // device layout [g][v][k]; host per trajectory: rec[g*KV + v]
        CK(cudaMemcpy(dev.data(), d.rec, sizeof(double) * (size_t)GK * K, cudaMemcpyDeviceToHost));
        for (int kk = 0; kk < K; ++kk) {
            long long gk = first + kk;
            Mom* mb = &mom[(size_t)(gk % MB) * GK];
            for (int gv = 0; gv < GK; ++gv) mom_add(&mb[gv], dev[(size_t)gv * K + kk]);
            for (int i = 0; i < d.N; ++i) { double v = dev[(size_t)((d.G - 1) * KV + i) * K + kk]; sum[i] += v; sq[i] += v * v; }
        }
        auto addu = [&](unsigned long long* p, unsigned long long& acc) {
            CK(cudaMemcpy(buf.data(), p, sizeof(unsigned long long) * K, cudaMemcpyDeviceToHost));
            for (int kk = 0; kk < K; ++kk) acc += buf[kk];
        };
        addu(d.fired, tot_fired); addu(d.cand, tot_cand); addu(d.mev, tot_mev); addu(d.ndiv, tot_div); addu(d.nwin, tot_win);
        if (d.split_on) { addu(d.hops, tot_hops); addu(d.draws, tot_draws); addu(d.nrm, tot_nrm); }
        if (d.tau_on) { addu(d.leaps, tot_leaps); addu(d.retries, tot_retries); }
    }
    double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    printf("@@ENERGY_STOP\n"); fflush(stdout);
    if (*n_bad) fprintf(stderr, "ssa_ir: %d trajectories met a propensity unbounded over its window\n", *n_bad);
    printf("{\"engine\":\"cuda_ir\",\"gpu\":\"%s\",\"species\":%d,\"reactions\":%d,\"t_end\":%g,\"trajectories\":%lld,"
           "\"seed\":%llu,\"batch\":%lld,\"launches\":%lld,\"events\":%llu,\"candidates\":%llu,\"model_events\":%llu,"
           "\"divisions\":%llu,\"windows\":%llu,\"unbounded\":%d,\"sim_wall_s\":%.4f,\"events_per_s\":%.6g,\"grid\":%d,"
           "\"values\":%d,\"voxel_parallel\":%d,\"mode\":\"%s\",\"split_dt\":%g,\"eps\":%g,\"stab\":%g,\"hops_per_traj\":%.6g,"
           "\"binomial_draws_per_traj\":%.6g,\"normal_approx_draws\":%llu,\"leaps\":%llu,\"ssa_steps\":%llu,\"retries\":%llu,\"mean\":[",
           prop_.name, d.N, d.M, d.T, NT, seed, B, launches, tot_fired, tot_cand, tot_mev, tot_div, tot_win, *n_bad, wall,
           tot_fired / wall, d.G, KV, vox, d.split_on ? "split" : d.tau_on ? "tau" : "exact", d.split_on ? d.sdt : 0.0,
           d.tau_on ? d.eps : 0.0, d.tau_on ? d.stab : 0.0, (double)tot_hops / NT, (double)tot_draws / NT, tot_nrm,
           tot_leaps, d.tau_on ? tot_fired : 0ULL, tot_retries);
    for (int i = 0; i < d.N; ++i) printf("%s%.8g", i ? "," : "", sum[i] / NT);
    printf("],\"var\":[");
    for (int i = 0; i < d.N; ++i) { double mu = sum[i] / NT; printf("%s%.8g", i ? "," : "", NT > 1 ? (sq[i] - NT * mu * mu) / (NT - 1) : 0.0); }
    printf("]");
    if (d.split_on) printf(",\"split_levels\":%d", d.split_levels);
    if (mom_wanted()) mom_print_b(stdout, mom.data(), GK, MB);
    printf("}\n");
    return *n_bad ? 3 : 0;
}
#endif
