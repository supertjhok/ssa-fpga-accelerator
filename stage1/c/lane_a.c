/* Bit-exact C copy of the Design A lane model (stage1/ssa_model/lane_a.py is the specification).
 *
 * Reads the text written by lane_a.export_text(): lane parameters, the -ln u and 1/A coefficient
 * tables, and the compiled model. Every operation mirrors the Python model, with 128-bit integers
 * where products exceed 64 bits. Python's floor shifts of negative numbers are arithmetic shifts
 * of signed __int128 here (gcc).
 *
 * Usage:
 *   lane_a MODEL.txt SEED FIRST NTRAJ MODE [THREADS]
 *     MODE traj    : one line per trajectory: index events t_final stalls trunc0 neg ovf absorbed gapx x...
 *     MODE moments : JSON with per-species mean, variance, 4th central moment and totals
 * Build: gcc -O2 -fopenmp -o lane_a.exe lane_a.c
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#ifdef _OPENMP
#include <omp.h>
#include "../../include/ssa_moments.h"
#endif

typedef unsigned __int128 u128;
typedef __int128 i128;

typedef struct {
    int xin, k, degree, D, F, G;
    i128 *c;              /* (2^k) x (degree+1) */
} SegPoly;

typedef struct {
    int W, Mc, count_bits, Ft, Hm, Wsel, Wtau;
    int64_t T_int;
    SegPoly ln1p, inv1p;
    int64_t ln2;
    int M, N;
    int64_t *x0;
    int64_t *C; int *ce;
    int *nr, *rs, *rn;    /* up to 2 reactants per reaction: rs[2j+i], rn[2j+i] */
    int *net_off, *net_s, *net_d;
} Model;

static void die(const char *m) { fprintf(stderr, "%s\n", m); exit(1); }

static i128 read_i128(FILE *f) {
    char buf[64];
    if (fscanf(f, "%63s", buf) != 1) die("read error");
    int neg = buf[0] == '-';
    i128 v = 0;
    for (char *p = buf + neg; *p; ++p) v = v * 10 + (*p - '0');
    return neg ? -v : v;
}
static int64_t read_i64(FILE *f) { return (int64_t)read_i128(f); }

static void read_segpoly(FILE *f, SegPoly *s, int64_t *ln2) {
    s->xin = (int)read_i64(f); s->k = (int)read_i64(f); s->degree = (int)read_i64(f);
    s->D = (int)read_i64(f); s->F = (int)read_i64(f); s->G = (int)read_i64(f);
    if (ln2) *ln2 = read_i64(f);
    size_t n = ((size_t)1 << s->k) * (s->degree + 1);
    s->c = malloc(n * sizeof(i128));
    for (size_t i = 0; i < n; ++i) s->c[i] = read_i128(f);
}

static Model load(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) die("cannot open model");
    char tag[32]; int ver;
    if (fscanf(f, "%31s %d", tag, &ver) != 2 || strcmp(tag, "LANE_A") || ver != 3) die("not a LANE_A 3 file");
    Model m;
    m.W = (int)read_i64(f); m.Mc = (int)read_i64(f); m.count_bits = (int)read_i64(f); m.Ft = (int)read_i64(f);
    m.T_int = read_i64(f);
    m.Hm = (int)read_i64(f);
    m.Wsel = (int)read_i64(f);
    m.Wtau = (int)read_i64(f);
    read_segpoly(f, &m.ln1p, &m.ln2);
    read_segpoly(f, &m.inv1p, NULL);
    m.M = (int)read_i64(f); m.N = (int)read_i64(f);
    m.x0 = malloc(sizeof(int64_t) * m.N);
    for (int i = 0; i < m.N; ++i) m.x0[i] = read_i64(f);
    m.C = malloc(sizeof(int64_t) * m.M); m.ce = malloc(sizeof(int) * m.M);
    m.nr = malloc(sizeof(int) * m.M); m.rs = calloc(2 * m.M, sizeof(int)); m.rn = calloc(2 * m.M, sizeof(int));
    m.net_off = malloc(sizeof(int) * (m.M + 1));
    int cap = 4 * m.M + 4, nn = 0;
    m.net_s = malloc(sizeof(int) * cap); m.net_d = malloc(sizeof(int) * cap);
    m.net_off[0] = 0;
    for (int j = 0; j < m.M; ++j) {
        m.C[j] = read_i64(f); m.ce[j] = (int)read_i64(f); m.nr[j] = (int)read_i64(f);
        if (m.nr[j] > 2) die("more than 2 reactant entries");
        for (int i = 0; i < m.nr[j]; ++i) { m.rs[2 * j + i] = (int)read_i64(f); m.rn[2 * j + i] = (int)read_i64(f); }
        int k = (int)read_i64(f);
        if (nn + k > cap) { cap = 2 * (nn + k); m.net_s = realloc(m.net_s, sizeof(int) * cap); m.net_d = realloc(m.net_d, sizeof(int) * cap); }
        for (int i = 0; i < k; ++i) { m.net_s[nn] = (int)read_i64(f); m.net_d[nn] = (int)read_i64(f); ++nn; }
        m.net_off[j + 1] = nn;
    }
    fclose(f);
    if (m.W + (64 - __builtin_clzll((uint64_t)m.M)) > 64) die("A0 could overflow 64 bits (M * 2^W)");
    return m;
}

/* ---- xoroshiro128** ---------------------------------------------------------------------- */
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
typedef struct { uint64_t s0, s1; } Rng;
static inline uint64_t next64(Rng *r) {
    uint64_t s0 = r->s0, s1 = r->s1, out = rotl(s0 * 5, 7) * 9;
    s1 ^= s0;
    r->s0 = rotl(s0, 24) ^ s1 ^ (s1 << 16);
    r->s1 = rotl(s1, 37);
    return out;
}
static void jump(Rng *r) {
    static const uint64_t J[2] = {0xDF900294D8F554A5ULL, 0x170865DF4B3201FCULL};
    uint64_t a0 = 0, a1 = 0;
    for (int w = 0; w < 2; ++w)
        for (int b = 0; b < 64; ++b) {
            if ((J[w] >> b) & 1) { a0 ^= r->s0; a1 ^= r->s1; }
            next64(r);
        }
    r->s0 = a0; r->s1 = a1;
}
static uint64_t splitmix(uint64_t *x) {
    *x += 0x9E3779B97F4A7C15ULL;
    uint64_t z = *x;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static Rng seed_state(uint64_t seed) {
    Rng r; uint64_t x = seed;
    r.s0 = splitmix(&x); r.s1 = splitmix(&x);
    if (!r.s0 && !r.s1) r.s1 = 1;
    return r;
}

/* ---- arithmetic helpers (Python semantics) -------------------------------------------------- */
static inline int bitlen128(u128 v) {
    uint64_t hi = (uint64_t)(v >> 64), lo = (uint64_t)v;
    if (hi) return 128 - __builtin_clzll(hi);
    return lo ? 64 - __builtin_clzll(lo) : 0;
}
static inline u128 round_sig(u128 h, int bits) {    /* round half up to `bits` significant bits */
    if (bits <= 0) return h;
    int s = bitlen128(h) - bits;
    return s > 0 ? ((h + ((u128)1 << (s - 1))) >> s) << s : h;
}
static inline i128 rshift_round(i128 v, int s) {   /* s >= 1 */
    return (v + ((i128)1 << (s - 1))) >> s;
}
static inline i128 segpoly(const SegPoly *p, uint64_t X) {
    int s = (int)(X >> (p->xin - p->k));
    uint64_t t = (X >> (p->xin - p->k - p->D)) & (((uint64_t)1 << p->D) - 1);
    const i128 *c = p->c + (size_t)s * (p->degree + 1);
    i128 acc = c[p->degree];
    for (int i = p->degree - 1; i >= 0; --i) acc = c[i] + rshift_round(acc * (i128)t, p->D);
    return p->G > 0 ? rshift_round(acc, p->G) : acc;
}
static inline i128 neglog(const Model *m, uint64_t U) {
    if (U >= ((uint64_t)1 << 53)) return 0;
    int n = 64 - __builtin_clzll(U);
    int z1 = 53 - n + 1;
    uint64_t X = (U << z1) - ((uint64_t)1 << 53);
    return (i128)z1 * m->ln2 - segpoly(&m->ln1p, X);
}
static inline i128 recip(const Model *m, uint64_t A, int *n) {
    *n = 64 - __builtin_clzll(A);
    uint64_t Xn = A << (64 - *n);
    uint64_t X = Xn - ((uint64_t)1 << 63);
    return segpoly(&m->inv1p, X);
}

typedef struct {
    int64_t events, stalls, trunc0, neg, ovf, t_final;
    int absorbed;
    int64_t maxcount;   /* largest species count reached (summary only) */
    int maxgap;         /* max over events of (largest - smallest) nonzero propensity binade */
    int64_t gapx;       /* events with a nonzero propensity below 20 kept bits: E - Emin > W - 20 */
} Stats;

static void simulate(const Model *m, Rng *r, int64_t *x, Stats *st, u128 *P, uint64_t *A) {
    const int M = m->M, W = m->W, FL = m->ln1p.F, FR = m->inv1p.F;
    const int64_t cmax = (m->count_bits >= 63) ? INT64_MAX : (((int64_t)1 << m->count_bits) - 1);
    memcpy(x, m->x0, sizeof(int64_t) * m->N);
    memset(st, 0, sizeof *st);
    for (int i = 0; i < m->N; ++i) if (x[i] > st->maxcount) st->maxcount = x[i];
    int64_t t = 0;
    Rng r_att;
    for (;;) {
        r_att = *r;                  /* start of this event attempt: the refill rule restarts from here */
        int haveE = 0, E = 0, Emin = 0;
        for (int j = 0; j < M; ++j) {
            u128 h;
            if (m->nr[j] == 0) h = 1;
            else if (m->nr[j] == 2) h = (u128)(uint64_t)x[m->rs[2 * j]] * (uint64_t)x[m->rs[2 * j + 1]];
            else {
                int64_t v = x[m->rs[2 * j]];
                h = m->rn[2 * j] == 1 ? (u128)(uint64_t)v : (v < 2 ? 0 : ((u128)(uint64_t)v * (uint64_t)(v - 1)) >> 1);
            }
            if (m->nr[j] && x[m->rs[2 * j]] < 0) h = 0;  /* never reached for valid models */
            h = round_sig(h, m->Hm);
            P[j] = (u128)(uint64_t)m->C[j] * h;
            if (P[j]) {
                int e = bitlen128(P[j]) + m->ce[j];
                if (!haveE || e > E) E = e;
                if (!haveE || e < Emin) Emin = e;
                haveE = 1;
            }
        }
        if (!haveE) { st->absorbed = 1; goto finish; }
        if (E - Emin > st->maxgap) st->maxgap = E - Emin;
        if (E - Emin > m->W - 20) st->gapx++;
        uint64_t A0 = 0;
        for (int j = 0; j < M; ++j) {
            if (!P[j]) { A[j] = 0; continue; }
            int sh = W - E + m->ce[j];
            u128 a = sh >= 0 ? (P[j] << sh) : (-sh >= 128 ? 0 : P[j] >> (-sh));
            A[j] = (uint64_t)a;
            if (!A[j]) st->trunc0++;
            A0 += A[j];
        }
        uint64_t U = (next64(r) >> 11) + 1;
        i128 L = neglog(m, U);
        int n;
        i128 R = recip(m, A0, &n);
        int sh = m->Ft - FL - FR - (n - 1) + W - E;
        i128 prod = (i128)(round_sig((u128)L, m->Wtau) * round_sig((u128)R, m->Wtau));   /* L >= 0, R > 0 */
        i128 tau;
        if (sh >= 0) {
            if (prod != 0 && bitlen128((u128)prod) + sh >= 126) goto finish;   /* beyond any T_end */
            tau = prod << sh;
        } else {
            int s = -sh;
            tau = s >= 120 ? 0 : rshift_round(prod, s);
        }
        if ((i128)t + tau >= (i128)m->T_int) goto finish;
        if (tau == 0) st->stalls++;
        uint64_t r2 = next64(r), target;
        if (m->Wsel > 0) {
            int n0 = 64 - __builtin_clzll(A0);
            int ssel = n0 > m->Wsel ? n0 - m->Wsel : 0;
            target = (uint64_t)((((u128)(r2 >> (64 - m->Wsel)) * (A0 >> ssel)) >> m->Wsel) << ssel);
        } else {
            target = (uint64_t)(((u128)r2 * A0) >> 64);
        }
        uint64_t acc = 0;
        int mu = M - 1;
        for (int j = 0; j < M; ++j) { acc += A[j]; if (acc > target) { mu = j; break; } }
        for (int q = m->net_off[mu]; q < m->net_off[mu + 1]; ++q) {
            int64_t v = x[m->net_s[q]] + m->net_d[q];
            if (v < 0) st->neg++;
            if (v > cmax) st->ovf++;
            if (v > st->maxcount) st->maxcount = v;
            x[m->net_s[q]] = v;
        }
        t += (int64_t)tau;
        st->events++;
    }
finish:
    *r = r_att;                      /* where the slot's next trajectory starts (refill) */
    next64(r);
    next64(r);
    st->t_final = t;
}

static void print_traj(long index, const Stats *s, const int64_t *x, int N) {
    printf("%ld %lld %lld %lld %lld %lld %lld %d %lld", index, (long long)s->events, (long long)s->t_final,
           (long long)s->stalls, (long long)s->trunc0, (long long)s->neg, (long long)s->ovf, s->absorbed,
           (long long)s->gapx);
    for (int q = 0; q < N; ++q) printf(" %lld", (long long)x[q]);
    printf("\n");
}

int main(int argc, char **argv) {
    if (argc < 6) die("usage: lane_a MODEL.txt SEED FIRST NTRAJ traj|moments [THREADS]\n"
                      "       lane_a MODEL.txt SEED FIRST NSTREAMS seq COUNTS.txt [THREADS]");
    Model m = load(argv[1]);
    uint64_t seed = strtoull(argv[2], NULL, 10);
    long first = atol(argv[3]), ntraj = atol(argv[4]);
    int traj_mode = strcmp(argv[5], "traj") == 0;
    int seq_mode = strcmp(argv[5], "seq") == 0;
    if (seq_mode && argc < 7) die("seq mode needs a counts file");
#ifdef _OPENMP
    if (argc > 6 + seq_mode) omp_set_num_threads(atoi(argv[6 + seq_mode]));
#endif
    /* stream start states: seed state jumped 2^64 * i */
    Rng *starts = malloc(sizeof(Rng) * ntraj);
    Rng r = seed_state(seed);
    for (long i = 0; i < first; ++i) jump(&r);
    for (long i = 0; i < ntraj; ++i) { starts[i] = r; jump(&r); }

    if (seq_mode) {
        /* stream i runs counts[i] trajectories back to back (a slot with refill); output in stream
           order, then sequence order, in the traj format */
        FILE *fc = fopen(argv[6], "r");
        if (!fc) die("cannot open the counts file");
        long *cnt = malloc(sizeof(long) * ntraj), *off = malloc(sizeof(long) * (ntraj + 1));
        off[0] = 0;
        for (long i = 0; i < ntraj; ++i) {
            if (fscanf(fc, "%ld", &cnt[i]) != 1) die("counts file: too few entries");
            off[i + 1] = off[i] + cnt[i];
        }
        fclose(fc);
        int64_t *XS = malloc(sizeof(int64_t) * m.N * (off[ntraj] ? off[ntraj] : 1));
        Stats *SS = malloc(sizeof(Stats) * (off[ntraj] ? off[ntraj] : 1));
        #pragma omp parallel
        {
            u128 *P = malloc(sizeof(u128) * m.M);
            uint64_t *A = malloc(sizeof(uint64_t) * m.M);
            #pragma omp for schedule(dynamic, 1)
            for (long i = 0; i < ntraj; ++i) {
                Rng rr = starts[i];
                for (long q = off[i]; q < off[i + 1]; ++q) simulate(&m, &rr, XS + (size_t)q * m.N, &SS[q], P, A);
            }
            free(P); free(A);
        }
        for (long i = 0; i < ntraj; ++i)
            for (long q = off[i]; q < off[i + 1]; ++q) print_traj(first + i, &SS[q], XS + (size_t)q * m.N, m.N);
        return 0;
    }

    int64_t *X = malloc(sizeof(int64_t) * m.N * ntraj);
    Stats *S = malloc(sizeof(Stats) * ntraj);
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    #pragma omp parallel
    {
        u128 *P = malloc(sizeof(u128) * m.M);
        uint64_t *A = malloc(sizeof(uint64_t) * m.M);
        #pragma omp for schedule(dynamic, 16)
        for (long i = 0; i < ntraj; ++i) {
            Rng rr = starts[i];
            simulate(&m, &rr, X + (size_t)i * m.N, &S[i], P, A);
        }
        free(P); free(A);
    }
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double wall = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);

    if (traj_mode) {
        for (long i = 0; i < ntraj; ++i) {
            Stats *s = &S[i];
            printf("%ld %lld %lld %lld %lld %lld %lld %d %lld", first + i, (long long)s->events, (long long)s->t_final,
                   (long long)s->stalls, (long long)s->trunc0, (long long)s->neg, (long long)s->ovf, s->absorbed,
                   (long long)s->gapx);
            for (int q = 0; q < m.N; ++q) printf(" %lld", (long long)X[(size_t)i * m.N + q]);
            printf("\n");
        }
        return 0;
    }
    long long ev = 0, stalls = 0, trunc0 = 0, neg = 0, ovf = 0, maxcount = 0, gapx = 0;
    int maxgap = 0;
    for (long i = 0; i < ntraj; ++i) {
        ev += S[i].events; stalls += S[i].stalls; trunc0 += S[i].trunc0; neg += S[i].neg; ovf += S[i].ovf;
        if (S[i].maxcount > maxcount) maxcount = S[i].maxcount;
        if (S[i].maxgap > maxgap) maxgap = S[i].maxgap;
        gapx += S[i].gapx;
    }
    printf("{\"engine\":\"lane_a_c\",\"trajectories\":%ld,\"events\":%lld,\"sim_wall_s\":%.4f,\"events_per_s\":%.6g,"
           "\"stalls\":%lld,\"truncated_to_zero\":%lld,\"negative\":%lld,\"overflow\":%lld,"
           "\"max_count\":%lld,\"max_gap_binades\":%d,\"gap_exceeded\":%lld,\"mean\":[",
           ntraj, ev, wall, ev / wall, stalls, trunc0, neg, ovf, maxcount, maxgap, gapx);
    int ns = m.N < 256 ? m.N : 256;
    double *mu = calloc(ns, sizeof(double));
    for (int q = 0; q < ns; ++q) {
        double s1 = 0;
        for (long i = 0; i < ntraj; ++i) s1 += (double)X[(size_t)i * m.N + q];
        mu[q] = s1 / ntraj;
        printf("%s%.10g", q ? "," : "", mu[q]);
    }
    printf("],\"var\":[");
    for (int q = 0; q < ns; ++q) {
        double s2 = 0;
        for (long i = 0; i < ntraj; ++i) { double d = X[(size_t)i * m.N + q] - mu[q]; s2 += d * d; }
        printf("%s%.10g", q ? "," : "", ntraj > 1 ? s2 / (ntraj - 1) : 0.0);
    }
    printf("],\"m4\":[");
    for (int q = 0; q < ns; ++q) {
        double s4 = 0;
        for (long i = 0; i < ntraj; ++i) { double d = X[(size_t)i * m.N + q] - mu[q]; s4 += d * d * d * d; }
        printf("%s%.10g", q ? "," : "", s4 / ntraj);
    }
    printf("]");
    if (mom_wanted()) {           /* every species, merged-able central sums (include/ssa_moments.h) */
        int MB = mom_batches();
        Mom *mm = mom_new(MB * m.N);
        for (long i = 0; i < ntraj; ++i)
            for (int q = 0; q < m.N; ++q) mom_add(&mm[(size_t)(i % MB) * m.N + q], (double)X[(size_t)i * m.N + q]);
        mom_print_b(stdout, mm, m.N, MB);
        free(mm);
    }
    printf("}\n");
    return 0;
}
