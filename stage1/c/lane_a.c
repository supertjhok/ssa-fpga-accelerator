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
 *   Timeline mode (LANE_A 4 through 7, export_text_tl; docs/board_tier1.md, docs/rational_lane.md):
 *     MODE moments : one trajectory per stream; moments of counts then observables ("grid", "mom_b"
 *                    grid-major, as study/hybrid.c) and the ARM's actions at pauses (include/ssa_w5.h)
 *     lane_a MODEL.txt SEED FIRST NSTREAMS recs COUNTS.txt [THREADS] : stream i runs counts[i]
 *                    trajectories back to back (a refilled slot); every record, one per line:
 *                    index kind k t events stalls trunc0 neg ovf gapx absorbed x...
 *                    (with SSA_RESUMES set, each pause is followed by a kind-3 line: the counts the
 *                    ARM's actions give, which the slot resumes with)
 *     lane_a MODEL.txt SEED FIRST NTRAJ weigh LAWS.txt OUT.bin [THREADS] : as moments, but every
 *                    trajectory's values with its path weight against the laws of LAWS.txt, which
 *                    hold the volume at each instant (ssafpga/window_error.py)
 *     lane_a MODEL.txt SEED FIRST NSTREAMS turns PER OUT.bin [THREADS] : PER trajectories per stream back to back;
 *                    for every record kind, turns since the record before, and of its actions the species
 *                    divided, random words and operations, as 5 int32 (ssafpga/promise.py)
 *     lane_a jobs IN.bin OUT.bin [THREADS] : times of jobs on the board (job_time.h)
 * Build: gcc -O2 -fopenmp -o lane_a.exe lane_a.c
 */
#include <stdint.h>
#include <limits.h>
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

#include "lane_math.h"

enum { TRIGGER_ACTION = 512 };     /* action index after the last hardware window */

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
    /* timeline mode (LANE_A 4 through 6; docs/board_tier1.md) */
    int tl, NW, WRAP0, GN;
    uint64_t G0, DG, dseed;
    uint64_t *wD; char *wpause, *wwrap;
    int64_t *wC; int *wce;          /* [w * M + j] */
    uint32_t *ablob; int *aoff;     /* actions of window w at ablob + aoff[w] (-1: none) */
    uint32_t *obs;                 /* LANE_A 5+: observable count, then length-prefixed codes */
    int trigger, below, ramp, falling; /* LANE_A 6: trigger species and ramp reaction, -1 if off */
    int64_t cut;
    int ntab;                       /* LANE_A 7: reactions 0 .. ntab - 1 read rate tables */
    int32_t *tab;                   /* [reaction][entry][c0 c1 c2 s] (ssa_model/rate_table.py) */
    int *targ;                      /* LANE_A 8: a b mode m of each table (rate_table.Arg), else NULL */
    uint32_t *wwt;                  /* LANE_A 8: [w][table][wa wb] */
    struct Laws *laws;              /* MODE weigh: the laws the windows stand for, else NULL */
} Model;

#define TAB_DEPTH 1024
/* f(u) = m * 2^(*s), u with 14 fraction bits (rate_table.py RateTable.at) */
static inline uint64_t rate_table(const int32_t *tab, uint64_t u, int *s) {
    uint64_t v = u >> 14;
    int o = v >= 64 ? 57 - __builtin_clzll(v) : 0;
    uint32_t a = v >= 64 ? (uint32_t)((o + 1) << 6 | ((v >> o) & 63)) : (uint32_t)v;
    int64_t t = (int64_t)((u >> o) & 16383);
    const int32_t *r = tab + 4 * (size_t)(a & (TAB_DEPTH - 1));
    int64_t acc = r[1] + ((r[2] * t) >> 13);
    *s = r[3];
    return (uint64_t)(((int64_t)r[0] * 16384 + acc * t) >> 15);
}


static double read_f64(FILE *f) {
    char buf[64];
    if (fscanf(f, "%63s", buf) != 1) die("read error");
    return strtod(buf, NULL);
}

/* the common timeline section (ssa_model.lane_a.export_text_tl) */
static void load_tl(FILE *f, Model *m, int ver) {
    char tag[8];
    if (fscanf(f, "%7s", tag) != 1 || strcmp(tag, "TL")) die("no TL section");
    m->tl = 1;
    m->G0 = (uint64_t)read_i128(f); m->DG = (uint64_t)read_i128(f); m->GN = (int)read_i64(f);
    m->WRAP0 = (int)read_i64(f); m->NW = (int)read_i64(f); m->dseed = (uint64_t)read_i128(f);
    int NW = m->NW, M = m->M;
    m->trigger = m->ramp = -1;
    if (ver >= 6) {
        i128 trigger = read_i128(f), cut = read_i128(f), below = read_i128(f);
        i128 ramp = read_i128(f), falling = read_i128(f);
        if (NW < 1 || NW > TRIGGER_ACTION) die("invalid timeline window count");
        if (trigger < -1 || trigger >= m->N || below < 0 || below > 1 || m->count_bits < 1 ||
            cut < 0 || cut > INT64_MAX || (m->count_bits < 63 && cut >= ((i128)1 << m->count_bits)))
            die("invalid timeline trigger");
        if (ramp < -1 || ramp >= M || falling < 0 || falling > 1) die("invalid timeline ramp");
        if (ramp >= 0 && m->Wsel != 48) die("timeline ramp requires Wsel = 48");
        m->trigger = (int)trigger; m->cut = (int64_t)cut; m->below = (int)below;
        m->ramp = (int)ramp; m->falling = (int)falling;
    }
    m->wD = malloc(sizeof(uint64_t) * NW); m->wpause = malloc(NW); m->wwrap = malloc(NW);
    m->wC = malloc(sizeof(int64_t) * NW * M); m->wce = malloc(sizeof(int) * NW * M);
    m->aoff = malloc(sizeof(int) * (m->trigger >= 0 ? TRIGGER_ACTION + 1 : NW));
    if (m->trigger >= 0) m->aoff[TRIGGER_ACTION] = -1;
    for (int w = 0; w < NW; ++w) {
        m->wD[w] = (uint64_t)read_i128(f); m->wpause[w] = (char)read_i64(f); m->wwrap[w] = (char)read_i64(f);
        for (int j = 0; j < M; ++j) { m->wC[w * M + j] = read_i64(f); m->wce[w * M + j] = (int)read_i64(f); }
        m->aoff[w] = -1;
    }
    int nact = (int)read_i64(f), cap = 64, nb = 0;
    m->ablob = malloc(sizeof(uint32_t) * cap);
#define PUT(v) do { if (nb == cap) { cap *= 2; m->ablob = realloc(m->ablob, sizeof(uint32_t) * cap); } m->ablob[nb++] = (uint32_t)(v); } while (0)
    for (int q = 0; q < nact; ++q) {
        i128 index = read_i128(f);
        if ((index < 0 || index >= NW) && !(m->trigger >= 0 && index == TRIGGER_ACTION))
            die("action for a window or trigger that does not exist");
        int w = (int)index, na = (int)read_i64(f);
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

static void load_observables(FILE *f, Model *m, int ver) {
    int64_t words = read_i64(f);
    if (ver >= 6 && words == 0) return;
    if (words < 1 || words > UINT32_MAX || (uint64_t)words > SIZE_MAX / sizeof(uint32_t))
        die("invalid observable program size");
    m->obs = malloc((size_t)words * sizeof(uint32_t));
    if (!m->obs) die("cannot allocate observable program");
    for (int64_t i = 0; i < words; ++i) {
        int64_t word = read_i64(f);
        if (word < 0 || word > UINT32_MAX) die("invalid observable program word");
        m->obs[i] = (uint32_t)word;
    }
    if (!w5_obs_valid(m->obs, (uint32_t)words, m->N)) die("invalid observable program");
}

static void load_tables(FILE *f, Model *m, int ver) {
    int64_t n = read_i64(f), depth = read_i64(f);
    if (n < 1 || n > m->M || (depth != 768 && depth != TAB_DEPTH) || m->count_bits != 17) die("invalid rate tables");
    m->ntab = (int)n;
    m->tab = calloc(4 * TAB_DEPTH * n, sizeof(int32_t));
    for (int64_t j = 0; j < n; ++j)
        for (int64_t i = 0; i < 4 * depth; ++i) m->tab[4 * TAB_DEPTH * j + i] = (int32_t)read_i64(f);
    if (ver >= 8) {
        m->targ = malloc(sizeof(int) * 4 * n);
        for (int j = 0; j < 4 * n; ++j) m->targ[j] = (int)read_i64(f);
        for (int j = 0; j < n; ++j) {
            const int *g = m->targ + 4 * j;
            if (g[0] < 0 || g[0] >= m->N || g[1] < -1 || g[1] >= m->N || g[2] < 0 || g[2] > 2 ||
                (g[2] == 1 && (g[3] < 0 || g[3] >= m->N)) || (g[2] == 2 && j + 1 >= n)) die("invalid rate table arguments");
        }
        m->wwt = malloc(sizeof(uint32_t) * 2 * (size_t)n * m->NW);
        for (int64_t i = 0; i < 2 * n * m->NW; i += 2) {
            int64_t a = read_i64(f), b = read_i64(f);
            if (a < 0 || b < 0 || a + b > 1 << 24) die("invalid rate table weights");
            m->wwt[i] = (uint32_t)a; m->wwt[i + 1] = (uint32_t)b;
        }
        return;
    }
    for (int j = 0; j < m->ntab; ++j)
        if (m->nr[j] != 1 || m->rn[2 * j] != 1) die("a rate table reads one species");
}

static Model load(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) die("cannot open model");
    char tag[32]; int ver;
    if (fscanf(f, "%31s %d", tag, &ver) != 2 || strcmp(tag, "LANE_A") || ver < 3 || ver > 8)
        die("not a LANE_A 3 to 8 file");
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
    if (ver >= 4) load_tl(f, &m, ver);
    if (ver >= 5) load_observables(f, &m, ver);
    if (ver >= 7) load_tables(f, &m, ver);
    fclose(f);
    if (m.W + (64 - __builtin_clzll((uint64_t)m.M)) > 64) die("A0 could overflow 64 bits (M * 2^W)");
    return m;
}

/* ---- path weights (MODE weigh) -------------------------------------------------------------------
 * In window w the lane gives reaction j the propensity b_j(x), constant in time. The law itself is a_j(x, t).
 * The likelihood ratio of a path of the lane, law against lane, is
 *     exp( sum over firings of ln(a_j / b_j)  -  integral of sum_j (a_j - b_j) dt )
 * over the reactions whose law reads a changing volume; the others contribute nothing. */
enum { L_N, L_C, L_P, L_V, L_ADD, L_SUB, L_MUL, L_DIV, L_POW, L_NEG, L_EXP, L_LOG, L_SIN, L_COS, L_TAN, L_TANH, L_OPS };
#define L_STACK 64
typedef struct { int op; double arg; } LawOp;
typedef struct Laws {
    int nc, np, na;                 /* compartments, parameters, reactions */
    int *of;                        /* reaction -> law or -1 */
    int *j, *len; LawOp **code;
    double *vol;                    /* [w][c][kind v0 k]: v0 exp(k s) or v0 + k s, s since the window's start */
    double *par;                    /* [w][p] */
    double *poly;                   /* [w][k][L_DEG + 1]: a law that is the lane's count factor times v(s), as a polynomial of
                                       v in u = 2 s / length - 1; and of its integral from u = -1, L_DEG + 2 terms, after it */
    int *sep;                       /* law k is of that kind */
    int *deg;                       /* [w][k] terms beyond are below rounding */
    double *half;                   /* [w] half the length, time units */
} Laws;
#define L_DEG 9
#define L_ROW (2 * L_DEG + 3)

static double law_at(const Laws *l, int k, int w, const int64_t *x, double s);

/* the polynomial of degree L_DEG through v at Chebyshev points, in powers of u, and its integral. Its relative error is about
   (change of ln v over the window / 4)^10 / 10!, so nothing at the lane's windows and below 1e-13 at 40 times wider ones */
static int law_poly(const Laws *l, int k, int w, double half, double *out) {
    double v[L_DEG + 1], c[L_DEG + 1], T0[L_DEG + 1] = {1}, T1[L_DEG + 1] = {0, 1}, *p = out, *q = out + L_DEG + 1;
    const int n = L_DEG + 1;
    for (int i = 0; i < n; ++i) v[i] = law_at(l, k, w, NULL, half * (1 + cos(M_PI * (i + 0.5) / n)));
    for (int j = 0; j < n; ++j) {
        c[j] = 0;
        for (int i = 0; i < n; ++i) c[j] += v[i] * cos(M_PI * j * (i + 0.5) / n);
        c[j] *= (j ? 2.0 : 1.0) / n;
        p[j] = 0;
    }
    for (int i = 0; i < n; ++i) p[i] += c[0] * T0[i] + c[1] * T1[i];
    for (int j = 2; j < n; ++j) {
        double T2[L_DEG + 1];
        for (int i = 0; i < n; ++i) { T2[i] = (i ? 2 * T1[i - 1] : 0) - T0[i]; p[i] += c[j] * T2[i]; }
        memcpy(T0, T1, sizeof T0); memcpy(T1, T2, sizeof T1);
    }
    q[0] = 0;
    for (int i = 0; i < n; ++i) q[i + 1] = p[i] / (i + 1) * half;
    int d = L_DEG;
    while (d > 0 && fabs(p[d]) < 1e-16 * fabs(p[0])) --d;
    return d;
}

/* P 2^e */
static inline double lane_rate(u128 P, int e) {
    if (P >> 63 || e < -1000 || e > 1000) return ldexp((double)P, e);
    const uint64_t bits = (uint64_t)(e + 1023) << 52;
    double two;
    memcpy(&two, &bits, sizeof two);
    return (double)(int64_t)P * two;
}

static inline double horner(const double *p, int deg, double u) {
    double r = p[deg];
    while (deg--) r = r * u + p[deg];
    return r;
}

/* the lane's count factor of a mass-action reaction */
static inline double count_factor(const Model *m, int j, const int64_t *x) {
    if (m->nr[j] == 0) return 1;
    const double a = (double)x[m->rs[2 * j]];
    if (m->nr[j] == 2) return a * (double)x[m->rs[2 * j + 1]];
    return m->rn[2 * j] == 1 ? a : 0.5 * a * (a - 1);
}

static Laws *load_laws(const char *path, const Model *m) {
    FILE *f = fopen(path, "r");
    if (!f) die("cannot open the laws");
    Laws *l = calloc(1, sizeof *l);
    l->nc = (int)read_i64(f); l->np = (int)read_i64(f); l->na = (int)read_i64(f);
    if (l->nc < 0 || l->np < 0 || l->na < 0 || l->na > m->M || read_i64(f) != m->NW) die("invalid laws");
    l->vol = malloc(sizeof(double) * (3 * (size_t)l->nc * m->NW + 1));
    l->par = malloc(sizeof(double) * ((size_t)l->np * m->NW + 1));
    for (int w = 0; w < m->NW; ++w) {
        for (int i = 0; i < 3 * l->nc; ++i) l->vol[(size_t)3 * l->nc * w + i] = read_f64(f);
        for (int i = 0; i < l->np; ++i) l->par[(size_t)l->np * w + i] = read_f64(f);
    }
    l->of = malloc(sizeof(int) * m->M);
    for (int j = 0; j < m->M; ++j) l->of[j] = -1;
    l->j = malloc(sizeof(int) * (l->na + 1)); l->len = malloc(sizeof(int) * (l->na + 1));
    l->code = malloc(sizeof(LawOp *) * (l->na + 1)); l->sep = calloc(l->na + 1, sizeof(int));
    for (int k = 0; k < l->na; ++k) {
        int j = (int)read_i64(f), len = (int)read_i64(f), depth = 0;
        l->sep[k] = len < 0;                     /* written as -len: volumes and parameters only, times the lane's count factor */
        if (len < 0) len = -len;
        if (j < 0 || j >= m->M || l->of[j] >= 0 || j == m->ramp || len < 1 || len > 100000) die("invalid law");
        l->j[k] = j; l->of[j] = k; l->len[k] = len;
        l->code[k] = malloc(sizeof(LawOp) * len);
        for (int o = 0; o < len; ++o) {
            int op = (int)read_i64(f);
            double v = read_f64(f);
            int lim = op == L_N ? m->N : op == L_P ? l->np : op == L_V ? l->nc : 0;
            if (op < 0 || op >= L_OPS || (lim && !(v >= 0 && v < lim)) || (!lim && op != L_C && op <= L_V) || (l->sep[k] && op == L_N)) die("invalid law");
            depth += op <= L_V ? 1 : op <= L_POW ? -1 : 0;
            if (depth < 1 || depth > L_STACK) die("invalid law");
            l->code[k][o] = (LawOp){op, v};
        }
        if (depth != 1) die("invalid law");
    }
    fclose(f);
    l->poly = calloc((size_t)m->NW * (l->na + 1) * L_ROW, sizeof(double));
    l->deg = calloc((size_t)m->NW * (l->na + 1), sizeof(int));
    l->half = malloc(sizeof(double) * m->NW);
    for (int w = 0; w < m->NW; ++w) {
        double len = ldexp((double)m->wD[w], -m->Ft), end = ldexp((double)m->T_int, -m->Ft);
        l->half[w] = 0.5 * (len < end ? len : end);          /* the last window may be endless */
        for (int k = 0; k < l->na; ++k)
            if (l->sep[k] && l->half[w] > 0)
                l->deg[(size_t)w * l->na + k] = law_poly(l, k, w, l->half[w], l->poly + ((size_t)w * l->na + k) * L_ROW);
    }
    return l;
}

/* law k at counts x, `s` time units into window w; 0 where it is undefined (0 / 0 at an empty count) */
static double law_at(const Laws *l, int k, int w, const int64_t *x, double s) {
    double st[L_STACK + 1];
    const double *vol = l->vol + (size_t)3 * l->nc * w, *par = l->par + (size_t)l->np * w;
    int n = 0;
    for (int o = 0; o < l->len[k]; ++o) {
        const LawOp *q = &l->code[k][o];
        const double *v;
        switch (q->op) {
        case L_N: st[n++] = (double)x[(int)q->arg]; break;
        case L_C: st[n++] = q->arg; break;
        case L_P: st[n++] = par[(int)q->arg]; break;
        case L_V: v = vol + 3 * (int)q->arg; st[n++] = v[0] == 1 ? v[1] * exp(v[2] * s) : v[1] + v[2] * s; break;
        case L_ADD: --n; st[n - 1] += st[n]; break;
        case L_SUB: --n; st[n - 1] -= st[n]; break;
        case L_MUL: --n; st[n - 1] *= st[n]; break;
        case L_DIV: --n; st[n - 1] /= st[n]; break;
        case L_POW: --n; st[n - 1] = pow(st[n - 1], st[n]); break;
        case L_NEG: st[n - 1] = -st[n - 1]; break;
        case L_EXP: st[n - 1] = exp(st[n - 1]); break;
        case L_LOG: st[n - 1] = log(st[n - 1]); break;
        case L_SIN: st[n - 1] = sin(st[n - 1]); break;
        case L_COS: st[n - 1] = cos(st[n - 1]); break;
        case L_TAN: st[n - 1] = tan(st[n - 1]); break;
        default: st[n - 1] = tanh(st[n - 1]);
        }
    }
    return isnan(st[0]) ? 0.0 : st[0];
}

/* - integral of sum_j (a_j - b_j) from s1 to s2, both in window w: 3-point Gauss-Legendre, whose error is of order
   (relative change of the volume)^6 */
static double law_dwell(const Model *m, const Laws *l, int w, const int64_t *x, const u128 *P, const int *ce, double s1, double s2) {
    static const double at[3] = {0.1127016653792583, 0.5, 0.8872983346207417}, wt[3] = {5.0 / 18, 8.0 / 18, 5.0 / 18};
    double sum = 0, sep = 0;
    if (s2 <= s1) return 0;
    const double u1 = s1 / l->half[w] - 1, u2 = s2 / l->half[w] - 1;
    for (int k = 0; k < l->na; ++k) {
        double a = 0;
        if (l->sep[k]) {
            const int j = l->j[k];
            const double *q = l->poly + ((size_t)w * l->na + k) * L_ROW + L_DEG + 1;
            const int d = l->deg[(size_t)w * l->na + k];
            sep += count_factor(m, j, x) * (horner(q, d + 1, u2) - horner(q, d + 1, u1)) - lane_rate(P[j], ce[j]) * (s2 - s1);
            continue;
        }
        for (int q = 0; q < 3; ++q) a += wt[q] * law_at(l, k, w, x, s1 + (s2 - s1) * at[q]);
        sum += a - lane_rate(P[l->j[k]], ce[l->j[k]]);
    }
    return -sum * (s2 - s1) - sep;
}

typedef struct {
    int64_t events, stalls, trunc0, neg, ovf, t_final;
    int absorbed;
    int64_t maxcount;   /* largest species count reached (summary only) */
    int maxgap;         /* max over events of (largest - smallest) nonzero propensity binade */
    int64_t gapx;       /* events with a nonzero propensity below 20 kept bits: E - Emin > W - 20 */
    double logw;        /* MODE weigh: ln of the path's weight so far */
    int64_t turns;      /* passes through the pipeline: events, thinned candidates and stops */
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
        i128 L = neglog(&m->ln1p, m->ln2, U);
        int n;
        i128 R = recip(&m->inv1p, A0, &n);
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
    double *logw;
    int64_t *turns;
} Recs;

static void recs_push(Recs *b, int kind, int k, uint64_t t, const Stats *s, int absorbed, const int64_t *x) {
    if (b->n == b->cap) {
        b->cap = b->cap ? 2 * b->cap : 64;
        b->kind = realloc(b->kind, sizeof(int) * b->cap); b->k = realloc(b->k, sizeof(int) * b->cap);
        b->absorbed = realloc(b->absorbed, sizeof(int) * b->cap); b->t = realloc(b->t, sizeof(uint64_t) * b->cap);
        b->st = realloc(b->st, sizeof(int64_t) * 6 * b->cap); b->x = realloc(b->x, sizeof(int64_t) * b->N * b->cap);
        b->logw = realloc(b->logw, sizeof(double) * b->cap); b->turns = realloc(b->turns, sizeof(int64_t) * b->cap);
    }
    long i = b->n++;
    b->kind[i] = kind; b->k[i] = k; b->absorbed[i] = absorbed; b->t[i] = t; b->logw[i] = s->logw; b->turns[i] = s->turns;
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

static inline void pause_tl(const Model *m, W5Rng *ds, int64_t *x, Recs *out, int action,
                            uint64_t t, const Stats *st, int absorbed, int64_t cmax) {
    recs_push(out, R_PAUSE, action, t, st, absorbed, x);
    if (m->aoff[action] >= 0) w5_apply(m->ablob + m->aoff[action], x, ds, cmax);
    if (out->resumes) recs_push(out, R_RESUME, action, t, st, absorbed, x);
}

static inline int trigger_true(const Model *m, const int64_t *x) {
    return m->trigger >= 0 && ((x[m->trigger] >= m->cut) ^ m->below);
}

/* table j at its two counts with window w's weights */
static inline uint64_t table_at(const Model *m, int w, int j, const int64_t *x, int *s) {
    const int *g = m->targ + 4 * j;
    const uint32_t *q = m->wwt + 2 * ((size_t)w * m->ntab + j);
    uint64_t u = (uint64_t)q[0] * ((uint64_t)x[g[0]] & 0x1FFFF);
    if (g[1] >= 0) u += (uint64_t)q[1] * ((uint64_t)x[g[1]] & 0x1FFFF);
    return rate_table(m->tab + (size_t)4 * TAB_DEPTH * j, u >> 6, s);
}

static void simulate_tl(const Model *m, Rng *r, W5Rng *ds, int64_t *x, Recs *out, u128 *P, uint64_t *A) {
    const int M = m->M, W = m->W, FL = m->ln1p.F, FR = m->inv1p.F;
    const int64_t cmax = (m->count_bits >= 63) ? INT64_MAX : (((int64_t)1 << m->count_bits) - 1);
    const uint64_t T = (uint64_t)m->T_int;
    Stats st;
    memcpy(x, m->x0, sizeof(int64_t) * m->N);
    memset(&st, 0, sizeof st);
    uint64_t t = 0, g = m->GN > 0 ? m->G0 : NEVER, nb = sat_add(0, m->wD[0]);
    int k = 0, w = 0, ce_tab[m->ntab ? M : 1];
    const Laws *laws = m->laws;
    const double unit = ldexp(1.0, -m->Ft);
    uint64_t ws = 0;                         /* start of window w */
    Rng r_att;
    for (;;) {
        r_att = *r;
        st.turns++;
        const int64_t *C = m->wC + (size_t)w * M;
        const int *ce = m->wce + (size_t)w * M;
        int haveE = 0, E = 0, Emin = 0;
        if (m->ntab) {
            memcpy(ce_tab, ce, sizeof(int) * M);
            ce = ce_tab;                     /* a table's exponent s adds to ce_j */
        }
        for (int j = 0; j < M; ++j) {
            u128 h;
            int64_t Cj = C[j];
            if (j < m->ntab && m->targ) {
                int s, s2;
                h = table_at(m, w, j, x, &s);
                if (m->targ[4 * j + 2] == 1) {        /* C x_m to 17 bits: at most 34 before */
                    uint64_t v = (uint64_t)Cj * ((uint64_t)x[m->targ[4 * j + 3]] & 0x1FFFF);
                    Cj = (int64_t)(uint64_t)round_sig(v, 17);
                } else if (m->targ[4 * j + 2] == 2) {
                    Cj = (int64_t)(table_at(m, w, j + 1, x, &s2) >> 7);
                    s += s2 + 7;
                }
                ce_tab[j] += s;
            } else if (j < m->ntab) {
                int s;
                h = rate_table(m->tab + (size_t)4 * TAB_DEPTH * j, ((uint64_t)x[m->rs[2 * j]] & 0x1FFFF) << 14, &s);
                ce_tab[j] += s;
            }
            else if (m->nr[j] == 0) h = 1;
            else if (m->nr[j] == 2) h = (u128)(uint64_t)x[m->rs[2 * j]] * (uint64_t)x[m->rs[2 * j + 1]];
            else {
                int64_t v = x[m->rs[2 * j]];
                h = m->rn[2 * j] == 1 ? (u128)(uint64_t)v : (v < 2 ? 0 : ((u128)(uint64_t)v * (uint64_t)(v - 1)) >> 1);
            }
            if (m->nr[j] && x[m->rs[2 * j]] < 0) h = 0;
            h = round_sig(h, m->Hm);
            P[j] = (u128)(uint64_t)Cj * h;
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
            i128 L = neglog(&m->ln1p, m->ln2, U);
            int n;
            i128 R = recip(&m->inv1p, A0, &n);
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
        if (laws) st.logw += law_dwell(m, laws, w, x, P, ce, (double)(t - ws) * unit, (double)((cross ? stop : t + (uint64_t)tau) - ws) * unit);
        if (cross) {
            *r = r_att; next64(r); next64(r);
            t = stop;
            if (kind == K_GRID) {
                recs_push(out, R_GRID, k, t, &st, !haveE, x);
                ++k;
                g = k >= m->GN ? NEVER : sat_add(g, m->DG);
            } else if (kind == K_WIN) {
                if (m->wpause[w]) pause_tl(m, ds, x, out, w, t, &st, !haveE, cmax);
                w = m->wwrap[w] ? m->WRAP0 : w + 1;
                if (w >= m->NW) die("timeline: ran past the last window");
                ws = nb;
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
        t += (uint64_t)tau;
        if (mu == m->ramp) {
            /* Selector uses the high 48 bits. Thin at candidate time with the low 16
               bits mapped to bin midpoints. A null event still consumes time and RNG. */
            int rising = ((u128)t << 17) >= (u128)T * (2 * (r2 & 65535) + 1);
            if (!(rising ^ m->falling)) continue;
        }
        if (laws && laws->of[mu] >= 0) {
            const int q = laws->of[mu];
            const double s = (double)(t - ws) * unit;
            const double a = laws->sep[q] ? count_factor(m, mu, x) * horner(laws->poly + ((size_t)w * laws->na + q) * L_ROW,
                                                                              laws->deg[(size_t)w * laws->na + q], s / laws->half[w] - 1)
                                          : law_at(laws, q, w, x, s);
            st.logw += log(a / lane_rate(P[mu], ce[mu]));
        }
        int before = trigger_true(m, x);
        for (int q = m->net_off[mu]; q < m->net_off[mu + 1]; ++q) {
            int64_t v = x[m->net_s[q]] + m->net_d[q];
            if (v < 0) st.neg++;
            if (v > cmax) st.ovf++;
            x[m->net_s[q]] = v;
        }
        st.events++;
        if (!before && trigger_true(m, x))
            pause_tl(m, ds, x, out, TRIGGER_ACTION, t, &st, 0, cmax);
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

/* random words and evaluated operations of an action's program at counts x (w5_apply) */
static void action_cost(const uint32_t *p, const int64_t *x, int32_t *divided, int32_t *words, int32_t *ops) {
    uint32_t nact = *p++;
    *divided = *words = *ops = 0;
    for (uint32_t a = 0; a < nact; ++a) {
        uint32_t kind = *p++, n = *p++;
        if (kind == 0) *divided += (int32_t)n;
        if (kind == 0) for (uint32_t i = 0; i < n; ++i) *words += (int32_t)((x[p[i]] + 63) / 64);
        p += n;
        if (kind) for (uint32_t i = 0; i < n; ++i) { uint32_t len = *p++; *ops += (int32_t)len; p += 3 * len; }
    }
}

#include "job_time.h"

int main(int argc, char **argv) {
    if (argc > 1 && strcmp(argv[1], "jobs") == 0) return job_main(argc, argv);
    if (argc < 6) die("usage: lane_a MODEL.txt SEED FIRST NTRAJ traj|moments [THREADS]\n"
                      "       lane_a MODEL.txt SEED FIRST NSTREAMS seq COUNTS.txt [THREADS]\n"
                      "       (LANE_A 4 through 6, timeline mode: MODE moments, or recs COUNTS.txt for every record)");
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
    if (m.tl && strcmp(argv[5], "turns") == 0) {
        if (argc < 8) die("turns mode needs the trajectories per stream and an output file");
#ifdef _OPENMP
        if (argc > 8) omp_set_num_threads(atoi(argv[8]));
#endif
        const long per = atol(argv[6]);
        int32_t **rows = calloc(ntraj, sizeof *rows);
        long *len = calloc(ntraj, sizeof *len);
        #pragma omp parallel
        {
            u128 *P = malloc(sizeof(u128) * m.M);
            uint64_t *A = malloc(sizeof(uint64_t) * m.M);
            int64_t *x = malloc(sizeof(int64_t) * m.N);
            Recs b; memset(&b, 0, sizeof b); b.N = m.N;
            #pragma omp for schedule(dynamic, 16)
            for (long i = 0; i < ntraj; ++i) {
                Rng rr = starts[i];
                W5Rng ds = w5_dstream(m.dseed, (uint64_t)(first + i));
                b.n = 0;
                for (long q = 0; q < per; ++q) simulate_tl(&m, &rr, &ds, x, &b, P, A);
                rows[i] = malloc(sizeof(int32_t) * 5 * (size_t)b.n);
                len[i] = b.n;
                int64_t before = 0;
                for (long q = 0; q < b.n; ++q) {
                    int32_t *o = rows[i] + 5 * q;
                    o[0] = b.kind[q]; o[1] = (int32_t)(b.turns[q] - before); o[2] = o[3] = o[4] = 0;
                    before = b.kind[q] == R_FINAL ? 0 : b.turns[q];
                    if (b.kind[q] == R_PAUSE && m.aoff[b.k[q]] >= 0)
                        action_cost(m.ablob + m.aoff[b.k[q]], b.x + (size_t)m.N * q, o + 2, o + 3, o + 4);
                }
            }
            free(P); free(A); free(x);
        }
        FILE *fo = fopen(argv[7], "wb");
        if (!fo) die("cannot write the turns");
        for (long i = 0; i < ntraj; ++i)
            if (fwrite(rows[i], 20, len[i], fo) != (size_t)len[i]) die("cannot write the turns");
        if (fclose(fo)) die("cannot write the turns");
        return 0;
    }
    if (m.tl && strcmp(argv[5], "weigh") == 0) {
        /* OUT.bin: per trajectory and output time, ln weight then counts and observables, as doubles */
        if (argc < 8) die("weigh mode needs the laws and an output file");
#ifdef _OPENMP
        if (argc > 8) omp_set_num_threads(atoi(argv[8]));
#endif
        m.laws = load_laws(argv[6], &m);
        int K = grid_points(&m), G = K + 1, nobs = m.obs ? (int)m.obs[0] : 0, row = 1 + m.N + nobs;
        double *out = malloc(sizeof(double) * (size_t)ntraj * G * row + 1);
        if (!out) die("cannot allocate the weighted values");
        long long ev = 0;
        struct timespec t0, t1;
        clock_gettime(CLOCK_MONOTONIC, &t0);
        #pragma omp parallel reduction(+:ev)
        {
            u128 *P = malloc(sizeof(u128) * m.M);
            uint64_t *A = malloc(sizeof(uint64_t) * m.M);
            int64_t *x = malloc(sizeof(int64_t) * m.N);
            Recs b; memset(&b, 0, sizeof b); b.N = m.N;
            #pragma omp for schedule(dynamic, 16)
            for (long i = 0; i < ntraj; ++i) {
                Rng rr = starts[i];
                W5Rng ds = w5_dstream(m.dseed, (uint64_t)(first + i));
                b.n = 0;
                simulate_tl(&m, &rr, &ds, x, &b, P, A);
                for (long q = 0; q < b.n; ++q) {
                    if (b.kind[q] == R_PAUSE) continue;
                    int gi = b.kind[q] == R_FINAL ? K : b.k[q];
                    if (gi > K) die("grid index out of range");
                    double *o = out + ((size_t)i * G + gi) * row;
                    const int64_t *counts = b.x + (size_t)m.N * q;
                    *o++ = b.logw[q];
                    for (int s = 0; s < m.N; ++s) *o++ = (double)counts[s];
                    const uint32_t *code = m.obs ? m.obs + 1 : NULL;
                    for (int j = 0; j < nobs; ++j) {
                        int len = (int)*code++;
                        *o++ = w5_eval(code, len, counts);
                        code += 3u * len;
                    }
                    if (b.kind[q] == R_FINAL) ev += b.st[6 * q];
                }
            }
            free(P); free(A); free(x);
        }
        clock_gettime(CLOCK_MONOTONIC, &t1);
        FILE *fo = fopen(argv[7], "wb");
        if (!fo || fwrite(out, sizeof(double) * G * row, ntraj, fo) != (size_t)ntraj || fclose(fo)) die("cannot write the weighted values");
        printf("{\"trajectories\":%ld,\"events\":%lld,\"grid\":%d,\"values\":%d,\"sim_wall_s\":%.4f}\n", ntraj, ev, G, row - 1,
               (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec));
        return 0;
    }
    if (m.tl) {
        /* Grid-major as in study/hybrid.c. Evaluate each observable on the same trajectory's
           counts before accumulating moments, including at the FINAL record. */
        int K = grid_points(&m), G = K + 1, MB = mom_batches();
        int nobs = m.obs ? (int)m.obs[0] : 0;
        if (m.N > INT_MAX / MB / G - nobs) die("timeline moments too large");
        int values = m.N + nobs, cells = MB * G * values;
        Mom *mom = mom_new(cells);
        if (!mom) die("cannot allocate timeline moments");
        long long ev = 0, pauses = 0, recn = 0;
        struct timespec t0, t1;
        clock_gettime(CLOCK_MONOTONIC, &t0);
        #pragma omp parallel reduction(+:ev,pauses,recn)
        {
            u128 *P = malloc(sizeof(u128) * m.M);
            uint64_t *A = malloc(sizeof(uint64_t) * m.M);
            int64_t *x = malloc(sizeof(int64_t) * m.N);
            Mom *loc = mom_new(cells);
            if (!loc) die("cannot allocate timeline moments");
            Recs b; memset(&b, 0, sizeof b); b.N = m.N;
            #pragma omp for schedule(dynamic, 16)
            for (long i = 0; i < ntraj; ++i) {
                Rng rr = starts[i];
                W5Rng ds = w5_dstream(m.dseed, (uint64_t)(first + i));
                b.n = 0;
                simulate_tl(&m, &rr, &ds, x, &b, P, A);
                Mom *mb = loc + (size_t)(i % MB) * G * values;
                for (long q = 0; q < b.n; ++q) {
                    if (b.kind[q] == R_PAUSE) { ++pauses; continue; }
                    int gi = b.kind[q] == R_FINAL ? K : b.k[q];
                    if (gi > K) die("grid index out of range");
                    Mom *row = mb + (size_t)gi * values;
                    const int64_t *counts = b.x + (size_t)m.N * q;
                    for (int s = 0; s < m.N; ++s) mom_add(&row[s], (double)counts[s]);
                    const uint32_t *code = m.obs ? m.obs + 1 : NULL;
                    for (int j = 0; j < nobs; ++j) {
                        int len = (int)*code++;
                        double v = w5_eval(code, len, counts);
                        if (!isfinite(v)) die("nonfinite timeline observable");
                        mom_add(&row[m.N + j], v);
                        code += 3u * len;
                    }
                    if (b.kind[q] == R_FINAL) ev += b.st[6 * q];
                }
                recn += b.n;
            }
            #pragma omp critical
            mom_merge_all(mom, loc, cells);
            free(P); free(A); free(x); free(loc);
        }
        if (nobs) {
            for (int i = 0; i < cells; ++i)
                if (!isfinite(mom[i].M2) || !isfinite(mom[i].M3) || !isfinite(mom[i].M4))
                    die("nonfinite timeline moments");
        }
        clock_gettime(CLOCK_MONOTONIC, &t1);
        double wall = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
        printf("{\"engine\":\"lane_a_c\",\"mode\":\"timeline\",\"trajectories\":%ld,\"events\":%lld,\"records\":%lld,"
               "\"pauses\":%lld,\"sim_wall_s\":%.4f,\"events_per_s\":%.6g,\"grid\":%d,\"values\":%d",
               ntraj, ev, recn, pauses, wall, ev / (wall > 0 ? wall : 1e-9), G, values);
        mom_print_b(stdout, mom, G * values, MB);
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
