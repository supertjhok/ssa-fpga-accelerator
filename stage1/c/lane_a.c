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
 *   Timeline mode (a LANE_A 4 file, export_text_tl; docs/board_tier1.md):
 *     MODE moments : one trajectory per stream; JSON with moments at every grid time ("grid", "mom_b"
 *                    grid-major, as study/hybrid.c) and the ARM's actions at pauses (include/ssa_w5.h)
 *     lane_a MODEL.txt SEED FIRST NSTREAMS recs COUNTS.txt [THREADS] : stream i runs counts[i]
 *                    trajectories back to back (a refilled slot); every record, one per line:
 *                    index kind k t events stalls trunc0 neg ovf gapx absorbed x...
 *                    (with SSA_RESUMES set, each pause is followed by a kind-3 line: the counts the
 *                    ARM's actions give, which the slot resumes with)
 * Build: gcc -O2 -fopenmp -o lane_a.exe lane_a.c
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include "../../include/ssa_w5.h"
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
    /* timeline mode (LANE_A 4; docs/board_tier1.md) */
    int tl, NW, WRAP0, GN;
    uint64_t G0, DG, dseed;
    uint64_t *wD; char *wpause, *wwrap;
    int64_t *wC; int *wce;          /* [w * M + j] */
    uint32_t *ablob; int *aoff;     /* actions of window w at ablob + aoff[w] (-1: none) */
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


static double read_f64(FILE *f) {
    char buf[64];
    if (fscanf(f, "%63s", buf) != 1) die("read error");
    return strtod(buf, NULL);
}

/* the timeline section of a LANE_A 4 file (ssa_model.lane_a.export_text_tl) */
static void load_tl(FILE *f, Model *m) {
    char tag[8];
    if (fscanf(f, "%7s", tag) != 1 || strcmp(tag, "TL")) die("LANE_A 4: no TL section");
    m->tl = 1;
    m->G0 = (uint64_t)read_i128(f); m->DG = (uint64_t)read_i128(f); m->GN = (int)read_i64(f);
    m->WRAP0 = (int)read_i64(f); m->NW = (int)read_i64(f); m->dseed = (uint64_t)read_i128(f);
    int NW = m->NW, M = m->M;
    m->wD = malloc(sizeof(uint64_t) * NW); m->wpause = malloc(NW); m->wwrap = malloc(NW);
    m->wC = malloc(sizeof(int64_t) * NW * M); m->wce = malloc(sizeof(int) * NW * M);
    m->aoff = malloc(sizeof(int) * NW);
    for (int w = 0; w < NW; ++w) {
        m->wD[w] = (uint64_t)read_i128(f); m->wpause[w] = (char)read_i64(f); m->wwrap[w] = (char)read_i64(f);
        for (int j = 0; j < M; ++j) { m->wC[w * M + j] = read_i64(f); m->wce[w * M + j] = (int)read_i64(f); }
        m->aoff[w] = -1;
    }
    int nact = (int)read_i64(f), cap = 64, nb = 0;
    m->ablob = malloc(sizeof(uint32_t) * cap);
#define PUT(v) do { if (nb == cap) { cap *= 2; m->ablob = realloc(m->ablob, sizeof(uint32_t) * cap); } m->ablob[nb++] = (uint32_t)(v); } while (0)
    for (int q = 0; q < nact; ++q) {
        int w = (int)read_i64(f), na = (int)read_i64(f);
        if (w < 0 || w >= NW) die("action for a window that does not exist");
        m->aoff[w] = nb;
        PUT(na);
        for (int a = 0; a < na; ++a) {
            char kind[4];
            if (fscanf(f, "%3s", kind) != 1) die("read error");
            int n = (int)read_i64(f);
            if (kind[0] == 'D') {
                PUT(0); PUT(n);
                for (int i = 0; i < n; ++i) PUT(read_i64(f));
            } else {
                if (n > W5_MAXASSIGN) die("too many assignments in one event");
                int tg[W5_MAXASSIGN], cl0 = nb;
                PUT(1); PUT(n);
                int base = nb;
                for (int i = 0; i < n; ++i) PUT(0);            /* targets, filled below */
                for (int i = 0; i < n; ++i) {
                    tg[i] = (int)read_i64(f);
                    int len = (int)read_i64(f);
                    PUT(len);
                    for (int o = 0; o < len; ++o) {
                        uint32_t op = (uint32_t)read_i64(f);
                        double v = read_f64(f);
                        uint64_t b; memcpy(&b, &v, sizeof b);
                        PUT(op); PUT((uint32_t)b); PUT((uint32_t)(b >> 32));
                    }
                }
                for (int i = 0; i < n; ++i) m->ablob[base + i] = (uint32_t)tg[i];
                (void)cl0;
            }
        }
    }
#undef PUT
}

static Model load(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) die("cannot open model");
    char tag[32]; int ver;
    if (fscanf(f, "%31s %d", tag, &ver) != 2 || strcmp(tag, "LANE_A") || (ver != 3 && ver != 4))
        die("not a LANE_A 3 or 4 file");
    Model m;
    memset(&m, 0, sizeof m);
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
    if (ver == 4) load_tl(f, &m);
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


/* ---- timeline mode (ssa_model.lane_a.simulate_tl) ------------------------------------------------ */
#define NEVER UINT64_MAX
enum { R_FINAL = 0, R_GRID = 1, R_PAUSE = 2, R_RESUME = 3 };   /* 3: the counts the ARM loads (SSA_RESUMES) */
enum { K_WIN = 0, K_GRID = 1, K_END = 2 };

typedef struct {                    /* records of one stream, in order */
    long n, cap; int N, resumes;
    int *kind, *k, *absorbed;
    uint64_t *t;
    int64_t *st;                    /* events stalls trunc0 neg ovf gapx */
    int64_t *x;
} Recs;

static void recs_push(Recs *b, int kind, int k, uint64_t t, const Stats *s, int absorbed, const int64_t *x) {
    if (b->n == b->cap) {
        b->cap = b->cap ? 2 * b->cap : 64;
        b->kind = realloc(b->kind, sizeof(int) * b->cap); b->k = realloc(b->k, sizeof(int) * b->cap);
        b->absorbed = realloc(b->absorbed, sizeof(int) * b->cap); b->t = realloc(b->t, sizeof(uint64_t) * b->cap);
        b->st = realloc(b->st, sizeof(int64_t) * 6 * b->cap); b->x = realloc(b->x, sizeof(int64_t) * b->N * b->cap);
    }
    long i = b->n++;
    b->kind[i] = kind; b->k[i] = k; b->absorbed[i] = absorbed; b->t[i] = t;
    int64_t *q = b->st + 6 * i;
    q[0] = s->events; q[1] = s->stalls; q[2] = s->trunc0; q[3] = s->neg; q[4] = s->ovf; q[5] = s->gapx;
    memcpy(b->x + (size_t)b->N * i, x, sizeof(int64_t) * b->N);
}

static inline uint64_t sat_add(uint64_t a, uint64_t b) { return a > NEVER - b ? NEVER : a + b; }

static inline int stop_of(uint64_t g, uint64_t nb, uint64_t T, uint64_t *stop) {
    if (nb <= g && nb <= T) { *stop = nb; return K_WIN; }
    if (g < T) { *stop = g; return K_GRID; }
    *stop = T; return K_END;
}

static void simulate_tl(const Model *m, Rng *r, W5Rng *ds, int64_t *x, Recs *out, u128 *P, uint64_t *A) {
    const int M = m->M, W = m->W, FL = m->ln1p.F, FR = m->inv1p.F;
    const int64_t cmax = (m->count_bits >= 63) ? INT64_MAX : (((int64_t)1 << m->count_bits) - 1);
    const uint64_t T = (uint64_t)m->T_int;
    Stats st;
    memcpy(x, m->x0, sizeof(int64_t) * m->N);
    memset(&st, 0, sizeof st);
    uint64_t t = 0, g = m->GN > 0 ? m->G0 : NEVER, nb = sat_add(0, m->wD[0]);
    int k = 0, w = 0;
    Rng r_att;
    for (;;) {
        r_att = *r;
        const int64_t *C = m->wC + (size_t)w * M;
        const int *ce = m->wce + (size_t)w * M;
        int haveE = 0, E = 0, Emin = 0;
        for (int j = 0; j < M; ++j) {
            u128 h;
            if (m->nr[j] == 0) h = 1;
            else if (m->nr[j] == 2) h = (u128)(uint64_t)x[m->rs[2 * j]] * (uint64_t)x[m->rs[2 * j + 1]];
            else {
                int64_t v = x[m->rs[2 * j]];
                h = m->rn[2 * j] == 1 ? (u128)(uint64_t)v : (v < 2 ? 0 : ((u128)(uint64_t)v * (uint64_t)(v - 1)) >> 1);
            }
            if (m->nr[j] && x[m->rs[2 * j]] < 0) h = 0;
            h = round_sig(h, m->Hm);
            P[j] = (u128)(uint64_t)C[j] * h;
            if (P[j]) {
                int e = bitlen128(P[j]) + ce[j];
                if (!haveE || e > E) E = e;
                if (!haveE || e < Emin) Emin = e;
                haveE = 1;
            }
        }
        uint64_t stop;
        int kind = stop_of(g, nb, T, &stop);
        int cross = !haveE;
        uint64_t A0 = 0;
        i128 tau = 0;
        if (!cross) {
            if (E - Emin > m->W - 20) st.gapx++;
            for (int j = 0; j < M; ++j) {
                if (!P[j]) { A[j] = 0; continue; }
                int sh = W - E + ce[j];
                u128 a = sh >= 0 ? (P[j] << sh) : (-sh >= 128 ? 0 : P[j] >> (-sh));
                A[j] = (uint64_t)a;
                if (!A[j]) st.trunc0++;
                A0 += A[j];
            }
            uint64_t U = (next64(r) >> 11) + 1;
            i128 L = neglog(m, U);
            int n;
            i128 R = recip(m, A0, &n);
            int sh = m->Ft - FL - FR - (n - 1) + W - E;
            i128 prod = (i128)(round_sig((u128)L, m->Wtau) * round_sig((u128)R, m->Wtau));
            if (sh >= 0) {
                if (prod != 0 && bitlen128((u128)prod) + sh >= 126) cross = 1;   /* beyond any stop */
                else tau = prod << sh;
            } else {
                int s = -sh;
                tau = s >= 120 ? 0 : rshift_round(prod, s);
            }
            if (!cross && (i128)t + tau >= (i128)stop) cross = 1;
        }
        if (cross) {
            *r = r_att; next64(r); next64(r);
            t = stop;
            if (kind == K_GRID) {
                recs_push(out, R_GRID, k, t, &st, !haveE, x);
                ++k;
                g = k >= m->GN ? NEVER : sat_add(g, m->DG);
            } else if (kind == K_WIN) {
                if (m->wpause[w]) {
                    recs_push(out, R_PAUSE, w, t, &st, !haveE, x);
                    if (m->aoff[w] >= 0) w5_apply(m->ablob + m->aoff[w], x, ds, cmax);
                    if (out->resumes) recs_push(out, R_RESUME, w, t, &st, !haveE, x);
                }
                w = m->wwrap[w] ? m->WRAP0 : w + 1;
                if (w >= m->NW) die("timeline: ran past the last window");
                nb = sat_add(nb, m->wD[w]);
            } else {
                recs_push(out, R_FINAL, k, t, &st, !haveE, x);
                return;
            }
            continue;
        }
        if (tau == 0) st.stalls++;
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
            if (v < 0) st.neg++;
            if (v > cmax) st.ovf++;
            x[m->net_s[q]] = v;
        }
        t += (uint64_t)tau;
        st.events++;
    }
}

static void print_rec(long index, const Recs *b, long i) {
    const int64_t *q = b->st + 6 * i;
    printf("%ld %d %d %llu %lld %lld %lld %lld %lld %lld %d", index, b->kind[i], b->k[i], (unsigned long long)b->t[i],
           (long long)q[0], (long long)q[1], (long long)q[2], (long long)q[3], (long long)q[4], (long long)q[5],
           b->absorbed[i]);
    for (int s = 0; s < b->N; ++s) printf(" %lld", (long long)b->x[(size_t)b->N * i + s]);
    printf("\n");
}

static int grid_points(const Model *m) {          /* GRID records per trajectory */
    int K = 0;
    for (uint64_t g = m->G0; K < m->GN && g < (uint64_t)m->T_int; g = sat_add(g, m->DG)) ++K;
    return K;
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
                      "       lane_a MODEL.txt SEED FIRST NSTREAMS seq COUNTS.txt [THREADS]\n"
                      "       (LANE_A 4, timeline mode: MODE moments, or recs COUNTS.txt for every record)");
    Model m = load(argv[1]);
    uint64_t seed = strtoull(argv[2], NULL, 10);
    long first = atol(argv[3]), ntraj = atol(argv[4]);
    int traj_mode = strcmp(argv[5], "traj") == 0;
    int seq_mode = strcmp(argv[5], "seq") == 0 || strcmp(argv[5], "recs") == 0;
    if (seq_mode && argc < 7) die("seq mode needs a counts file");
#ifdef _OPENMP
    if (argc > 6 + seq_mode) omp_set_num_threads(atoi(argv[6 + seq_mode]));
#endif
    /* stream start states: seed state jumped 2^64 * i */
    Rng *starts = malloc(sizeof(Rng) * ntraj);
    Rng r = seed_state(seed);
    for (long i = 0; i < first; ++i) jump(&r);
    for (long i = 0; i < ntraj; ++i) { starts[i] = r; jump(&r); }


    if (m.tl && (seq_mode || strcmp(argv[5], "recs") == 0)) {
        /* stream i runs counts[i] trajectories back to back; every record, in stream order */
        FILE *fc = fopen(argv[6], "r");
        if (!fc) die("cannot open the counts file");
        long *cnt = malloc(sizeof(long) * ntraj);
        for (long i = 0; i < ntraj; ++i) if (fscanf(fc, "%ld", &cnt[i]) != 1) die("counts file: too few entries");
        fclose(fc);
        Recs *RB = calloc(ntraj, sizeof(Recs));
        #pragma omp parallel
        {
            u128 *P = malloc(sizeof(u128) * m.M);
            uint64_t *A = malloc(sizeof(uint64_t) * m.M);
            int64_t *x = malloc(sizeof(int64_t) * m.N);
            #pragma omp for schedule(dynamic, 1)
            for (long i = 0; i < ntraj; ++i) {
                Rng rr = starts[i];
                W5Rng ds = w5_dstream(m.dseed, (uint64_t)(first + i));
                RB[i].N = m.N;
                RB[i].resumes = getenv("SSA_RESUMES") != NULL;
                for (long q = 0; q < cnt[i]; ++q) simulate_tl(&m, &rr, &ds, x, &RB[i], P, A);
            }
            free(P); free(A); free(x);
        }
        for (long i = 0; i < ntraj; ++i)
            for (long q = 0; q < RB[i].n; ++q) print_rec(first + i, &RB[i], q);
        return 0;
    }
    if (m.tl) {
        /* one trajectory per stream; moments of the counts at every grid time (the GRID records,
           then T), grid-major, as study/hybrid.c */
        int K = grid_points(&m), G = K + 1, MB = mom_batches();
        Mom *mom = mom_new(MB * G * m.N);
        long long ev = 0, pauses = 0, recn = 0;
        struct timespec t0, t1;
        clock_gettime(CLOCK_MONOTONIC, &t0);
        #pragma omp parallel reduction(+:ev,pauses,recn)
        {
            u128 *P = malloc(sizeof(u128) * m.M);
            uint64_t *A = malloc(sizeof(uint64_t) * m.M);
            int64_t *x = malloc(sizeof(int64_t) * m.N);
            Mom *loc = mom_new(MB * G * m.N);
            Recs b; memset(&b, 0, sizeof b); b.N = m.N;
            #pragma omp for schedule(dynamic, 16)
            for (long i = 0; i < ntraj; ++i) {
                Rng rr = starts[i];
                W5Rng ds = w5_dstream(m.dseed, (uint64_t)(first + i));
                b.n = 0;
                simulate_tl(&m, &rr, &ds, x, &b, P, A);
                Mom *mb = loc + (size_t)(i % MB) * G * m.N;
                for (long q = 0; q < b.n; ++q) {
                    if (b.kind[q] == R_PAUSE) { ++pauses; continue; }
                    int gi = b.kind[q] == R_FINAL ? K : b.k[q];
                    if (gi > K) die("grid index out of range");
                    for (int s = 0; s < m.N; ++s) mom_add(&mb[(size_t)gi * m.N + s], (double)b.x[(size_t)m.N * q + s]);
                    if (b.kind[q] == R_FINAL) ev += b.st[6 * q];
                }
                recn += b.n;
            }
            #pragma omp critical
            mom_merge_all(mom, loc, MB * G * m.N);
            free(P); free(A); free(x); free(loc);
        }
        clock_gettime(CLOCK_MONOTONIC, &t1);
        double wall = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
        printf("{\"engine\":\"lane_a_c\",\"mode\":\"timeline\",\"trajectories\":%ld,\"events\":%lld,\"records\":%lld,"
               "\"pauses\":%lld,\"sim_wall_s\":%.4f,\"events_per_s\":%.6g,\"grid\":%d,\"values\":%d",
               ntraj, ev, recn, pauses, wall, ev / (wall > 0 ? wall : 1e-9), G, m.N);
        mom_print_b(stdout, mom, G * m.N, MB);
        printf("}\n");
        return 0;
    }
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
