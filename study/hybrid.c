/* hybrid: HRSSA-style hybrid simulation (after Marchetti, Priami, Thanh, J. Comput. Phys. 317, 2016), for the
 * study (study/approximation_methods.md). Double precision, OpenMP over trajectories. Not bit-exact.
 *
 * Partition (adaptive, every T/NPART): a reaction is FAST if every species it touches (reactants and changed
 * species) has at least THETA molecules and its propensity is at least FMIN per T/100 (a_j * T/100 >= FMIN;
 * a rate test, independent of NPART). Repartition times start at T*1e-5 and double up to T/NPART, so the initial
 * transient is not left exact for a whole window; a repartition rebuilds only the intervals of species whose role
 * changed and the bounds of reactions whose fast flag changed or that read such a species. Species touched by a
 * fast reaction are CONTINUOUS. Fast reactions are
 * integrated (explicit Euler-Maruyama) as the chemical Langevin equation (MODE 1) or as ODEs (MODE 0). Slow
 * reactions fire exactly by RSSA thinning: candidates at rate sum_j a_hi_j over the slow reactions, j drawn in
 * proportion to a_hi_j, accepted with probability a_j(x(t))/a_hi_j. The bounds a_hi/a_lo hold while every
 * species stays inside its fluctuation interval [x(1-DELTA), x(1+DELTA)] (width 0 at x = 0); continuous species
 * drift inside their intervals without any update, and an exit (by drift or by a slow event) rebuilds the
 * bounds of the reactions using that species. A continuous step is limited by relative change EPSC per species
 * and by STAB / lambda_max (lambda: per-molecule consumption rate of a fast reaction), and stops at the next
 * candidate time, so slow propensities are sampled at the right state up to the Euler step's error.
 *
 * With no fast reactions this is exact RSSA.
 *
 * Volume growth (env HYBRID_GROWTH=g, HYBRID_DIVIDE=1, HYBRID_DV=0.01): V(t) = exp(g (t - t_birth)), so a reaction
 * of molecular order n has propensity a_j(x) V^(1-n) (zero-order grows, bimolecular dilutes). Bounds hold over a
 * window in which V changes by at most DV: a_lo/a_hi take the min/max of the volume factor over the window, so
 * thinning stays exact for the time-dependent rates (the rejection-based treatment of time-dependent rates, Thanh
 * & Priami 2015). At V = 2 (t = ln 2 / g) with HYBRID_DIVIDE=1 the cell divides: every count -> Binomial(n, 1/2)
 * and one daughter is followed (a lineage).
 *
 * Model IR v2 (docs/work_plan.md W3): MODEL.txt may also be in the `ssair 1` format of compiler/ir.py to_text:
 * compartments with constant, exponential or linear volume laws and division (binomial, or kept for replicated
 * species), mass action of any order with volume and parameter scales, rate laws as stack programs (rational,
 * general, time-dependent), time and state events, observables, and an output grid (moments at every grid time,
 * grid-time major, species then observables). RSSA bounds of a program come from interval arithmetic over the
 * species' fluctuation intervals, the window's volume range and, for laws that read t, the window's time range
 * (windows of at most T/100, env HYBRID_TWIN as a fraction of T), so thinning stays exact. State events are
 * checked after every slow event and at every window end. In the old format the env growth below still applies.
 *
 * Usage: hybrid MODEL.txt T NTRAJ SEED THETA FMIN NPART MODE [DELTA 0.1] [EPSC 0.005] [STAB 0.01] [THREADS]
 *   (EPSC 0.02 / STAB 0.05 biased BCR means by up to 5 sigma at THETA 100; 0.005 / 0.01 did not)
 *   MODEL.txt as for netstat.c. Output JSON: mean and variance at T, slow events, candidates, continuous
 *   steps, fast propensity evaluations, Gaussian draws, exits, average number of fast reactions, partitions and
 *   bound rebuilds per trajectory. HYBRID_TRACE=1 prints the fast-set size at every partition to stderr.
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "../include/ssa_moments.h"
#ifdef _OPENMP
#include <omp.h>
#endif

/* ---- stack programs (compiler/ir.py OPS order) ---- */
enum { OP_N, OP_C, OP_P, OP_V, OP_T, OP_ADD, OP_SUB, OP_MUL, OP_DIV, OP_POW, OP_NEG, OP_EXP, OP_LOG, OP_SIN, OP_COS,
       OP_TAN, OP_TANH, OP_ABS, OP_FLOOR, OP_CEIL, OP_NOT, OP_LT, OP_LE, OP_GT, OP_GE, OP_EQ, OP_NE, OP_AND, OP_OR,
       OP_PW, NOPS };
typedef struct { int op, i; double v; } Op;
typedef struct { int n; Op *o; } Prog;

typedef struct {
    int nre, *rs, *rn, nnet, *ns, *nd, ord; double c;   /* reactants (programs: the species they read, rn 1) */
    int nsc, *sk, *si; double *se;                      /* scales: kind 0 volume of compartment si, 1 parameter si */
    int isprog; Prog pr;
    int vt;                                             /* bound depends on a varying volume or on t */
} Rx;
typedef struct { double size, rate, at, reset; int kind; } Comp;    /* kind 0 constant, 1 exponential, 2 linear */
typedef struct { int kind; double t; Prog trig; int init, na, *at, *ai; Prog *av; } Ev;

static int M, N, NC = 1, NP = 0, NE = 0, NO = 0, G = 1, K, *x0, *dep_off, *dep, *scomp, *part, MAXOPS = 1;
static int NVARY = 0, TDEP = 0, WIN = 0, NTE = 0, NSE = 0, *TEV, *SEV, NEWFMT = 0;
static Rx *R;
static Comp *CP;
static double *P0, *grid;
static Ev *EV;
static Prog *OB;
static double THETA, FMIN, DELTA = 0.1, EPSC = 0.005, STAB = 0.01, TWIN = 0.01;
static int NPART, MODE, TRACE;
static double GROW = 0, DV = 0.01;   /* old format: volume growth rate (1/time); relative volume change per bound window */
static int DIVIDE = 0;

static void die(const char *m) { fprintf(stderr, "hybrid: %s\n", m); exit(2); }

static double num(FILE *f) {
    char b[64];
    if (fscanf(f, "%63s", b) != 1) die("unexpected end of model");
    return strtod(b, NULL);
}
static int inum(FILE *f) { return (int)num(f); }

static void read_prog(FILE *f, Prog *p) {
    p->n = inum(f);
    p->o = malloc(sizeof(Op) * (p->n + 1));
    for (int k = 0; k < p->n; ++k) {
        int op = inum(f); double a = num(f);
        if (op < 0 || op >= NOPS) die("bad opcode");
        p->o[k].op = op; p->o[k].v = a; p->o[k].i = (int)a;
    }
    if (p->n > MAXOPS) MAXOPS = p->n;
}

static void finish(void) {   /* dependency lists: species -> reactions whose propensity reads it */
    int *cnt = calloc(N + 1, sizeof(int)), *fill = calloc(N, sizeof(int));
    for (int j = 0; j < M; ++j) for (int k = 0; k < R[j].nre; ++k) cnt[R[j].rs[k] + 1]++;
    dep_off = calloc(N + 1, sizeof(int));
    for (int i = 0; i < N; ++i) dep_off[i + 1] = dep_off[i] + cnt[i + 1];
    dep = malloc(sizeof(int) * (dep_off[N] + 1));
    for (int j = 0; j < M; ++j) for (int k = 0; k < R[j].nre; ++k) { int s = R[j].rs[k]; dep[dep_off[s] + fill[s]++] = j; }
    free(cnt); free(fill);
    for (int c = 0; c < NC; ++c) if (CP[c].kind) NVARY++;
    for (int j = 0; j < M; ++j) {
        Rx *r = &R[j];
        if (r->isprog) {
            for (int k = 0; k < r->pr.n; ++k) {
                if (r->pr.o[k].op == OP_T) { r->vt = 1; TDEP = 1; }
                if (r->pr.o[k].op == OP_V && CP[r->pr.o[k].i].kind) r->vt = 1;
            }
        } else for (int k = 0; k < r->nsc; ++k) if (r->sk[k] == 0 && CP[r->si[k]].kind) r->vt = 1;
    }
    WIN = NVARY > 0 || TDEP;
    K = N + NO;
}

static void load_old(FILE *f) {
    if (fscanf(f, "%d %d", &M, &N) != 2) die("bad header");
    x0 = malloc(sizeof(int) * N);
    for (int i = 0; i < N; ++i) if (fscanf(f, "%d", &x0[i]) != 1) die("bad x0");
    R = calloc(M, sizeof(Rx));
    for (int j = 0; j < M; ++j) {
        Rx *r = &R[j];
        if (fscanf(f, "%lf %d", &r->c, &r->nre) != 2) die("bad reaction");
        r->rs = malloc(sizeof(int) * (r->nre + 1)); r->rn = malloc(sizeof(int) * (r->nre + 1));
        for (int k = 0; k < r->nre; ++k) { if (fscanf(f, "%d %d", &r->rs[k], &r->rn[k]) != 2) die("bad reactant"); r->ord += r->rn[k]; }
        if (fscanf(f, "%d", &r->nnet) != 1) die("bad net");
        r->ns = malloc(sizeof(int) * (r->nnet + 1)); r->nd = malloc(sizeof(int) * (r->nnet + 1));
        for (int k = 0; k < r->nnet; ++k) if (fscanf(f, "%d %d", &r->ns[k], &r->nd[k]) != 2) die("bad change");
        if (GROW > 0 && r->ord != 1) {   /* env growth: V^(1 - order) on the one compartment */
            r->nsc = 1; r->sk = calloc(1, sizeof(int)); r->si = calloc(1, sizeof(int));
            r->se = malloc(sizeof(double)); r->se[0] = 1 - r->ord;
        }
    }
    CP = calloc(1, sizeof(Comp));
    CP[0].size = 1; CP[0].kind = GROW > 0; CP[0].rate = GROW; CP[0].at = DIVIDE && GROW > 0 ? 2 : 0; CP[0].reset = 1;
    scomp = calloc(N, sizeof(int)); part = calloc(N, sizeof(int));
    grid = malloc(sizeof(double));     /* set to T in main */
}

static void load_new(FILE *f) {
    char tag[16];
    if (fscanf(f, "%15s", tag) != 1 || strcmp(tag, "1")) die("ssair version");
    NEWFMT = 1;
    N = inum(f); M = inum(f); NC = inum(f); NP = inum(f); NE = inum(f); NO = inum(f); G = inum(f);
    if (G < 1 || NC < 1) die("bad ssair header");
    x0 = malloc(sizeof(int) * N); scomp = malloc(sizeof(int) * N); part = malloc(sizeof(int) * N);
    for (int i = 0; i < N; ++i) x0[i] = inum(f);
    for (int i = 0; i < N; ++i) scomp[i] = inum(f);
    for (int i = 0; i < N; ++i) part[i] = inum(f);
    grid = malloc(sizeof(double) * G);
    for (int g = 0; g < G; ++g) grid[g] = num(f);
    CP = calloc(NC, sizeof(Comp));
    for (int c = 0; c < NC; ++c) {
        CP[c].size = num(f); CP[c].kind = inum(f); CP[c].rate = num(f); CP[c].at = num(f); CP[c].reset = num(f);
        if (CP[c].kind == 0) CP[c].at = 0;
        if (CP[c].at > 0 && CP[c].rate <= 0) die("division needs a growing compartment");
    }
    P0 = malloc(sizeof(double) * (NP + 1));
    for (int k = 0; k < NP; ++k) P0[k] = num(f);
    R = calloc(M, sizeof(Rx));
    for (int j = 0; j < M; ++j) {
        Rx *r = &R[j];
        r->isprog = inum(f);
        if (!r->isprog) {
            r->c = num(f); r->nre = inum(f);
            r->rs = malloc(sizeof(int) * (r->nre + 1)); r->rn = malloc(sizeof(int) * (r->nre + 1));
            for (int k = 0; k < r->nre; ++k) { r->rs[k] = inum(f); r->rn[k] = inum(f); r->ord += r->rn[k]; }
            r->nsc = inum(f);
            r->sk = malloc(sizeof(int) * (r->nsc + 1)); r->si = malloc(sizeof(int) * (r->nsc + 1));
            r->se = malloc(sizeof(double) * (r->nsc + 1));
            for (int k = 0; k < r->nsc; ++k) { r->sk[k] = inum(f); r->si[k] = inum(f); r->se[k] = num(f); }
        } else {
            read_prog(f, &r->pr);
            char *seen = calloc(N, 1);
            r->rs = malloc(sizeof(int) * (N + 1)); r->rn = malloc(sizeof(int) * (N + 1));
            for (int k = 0; k < r->pr.n; ++k)
                if (r->pr.o[k].op == OP_N && !seen[r->pr.o[k].i]) { seen[r->pr.o[k].i] = 1; r->rs[r->nre] = r->pr.o[k].i; r->rn[r->nre++] = 1; }
            free(seen);
            r->ord = 1;
        }
        r->nnet = inum(f);
        r->ns = malloc(sizeof(int) * (r->nnet + 1)); r->nd = malloc(sizeof(int) * (r->nnet + 1));
        for (int k = 0; k < r->nnet; ++k) { r->ns[k] = inum(f); r->nd[k] = inum(f); }
    }
    EV = calloc(NE + 1, sizeof(Ev));
    TEV = malloc(sizeof(int) * (NE + 1)); SEV = malloc(sizeof(int) * (NE + 1));
    for (int e = 0; e < NE; ++e) {
        Ev *v = &EV[e];
        v->kind = inum(f);
        if (v->kind == 0) { v->t = num(f); TEV[NTE++] = e; } else { read_prog(f, &v->trig); SEV[NSE++] = e; }
        v->init = inum(f); v->na = inum(f);
        v->at = malloc(sizeof(int) * (v->na + 1)); v->ai = malloc(sizeof(int) * (v->na + 1)); v->av = malloc(sizeof(Prog) * (v->na + 1));
        for (int a = 0; a < v->na; ++a) { v->at[a] = inum(f); v->ai[a] = inum(f); read_prog(f, &v->av[a]); }
    }
    for (int a = 1; a < NTE; ++a) for (int b = a; b > 0 && EV[TEV[b]].t < EV[TEV[b - 1]].t; --b) { int q = TEV[b]; TEV[b] = TEV[b - 1]; TEV[b - 1] = q; }
    OB = malloc(sizeof(Prog) * (NO + 1));
    for (int o = 0; o < NO; ++o) read_prog(f, &OB[o]);
}

static void load(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) die("cannot open model");
    char tag[16];
    long pos = ftell(f);
    if (fscanf(f, "%15s", tag) == 1 && !strcmp(tag, "ssair")) load_new(f);
    else { fseek(f, pos, SEEK_SET); load_old(f); }
    fclose(f);
    finish();
}

/* ---- point and interval evaluation ---- */
static double peval(const Prog *p, const double *x, const double *V, const double *P, double t, double *s) {
    int sp = 0;
    for (int k = 0; k < p->n; ++k) {
        const Op *o = &p->o[k];
        double a, b;
        switch (o->op) {
        case OP_N: s[sp++] = x[o->i]; break;
        case OP_C: s[sp++] = o->v; break;
        case OP_P: s[sp++] = P[o->i]; break;
        case OP_V: s[sp++] = V[o->i]; break;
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
            int n = o->i, r = o->op == OP_AND;
            for (int q = sp - n; q < sp; ++q) { int v = s[q] != 0; r = o->op == OP_AND ? (r && v) : (r || v); }
            sp -= n; s[sp++] = r; break;
        }
        case OP_PW: {
            int n = o->i, base = sp - (2 * n + 1);
            double out = s[sp - 1];
            for (int q = 0; q < n; ++q) if (s[base + 2 * q + 1] != 0) { out = s[base + 2 * q]; break; }
            sp = base; s[sp++] = out; break;
        }
        default:
            b = s[--sp]; a = s[sp - 1];
            switch (o->op) {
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

static inline double mn4(double a, double b, double c, double d) { return fmin(fmin(a, b), fmin(c, d)); }
static inline double mx4(double a, double b, double c, double d) { return fmax(fmax(a, b), fmax(c, d)); }
static inline double zmul(double a, double b) { return (a == 0 || b == 0) ? 0 : a * b; }
static void imul(double al, double ah, double bl, double bh, double *l, double *h) {
    double p1 = zmul(al, bl), p2 = zmul(al, bh), p3 = zmul(ah, bl), p4 = zmul(ah, bh);
    *l = mn4(p1, p2, p3, p4); *h = mx4(p1, p2, p3, p4);
}
static void ipow(double al, double ah, double p, double *l, double *h) {
    if (al >= 0) {
        if (p >= 0) { *l = (al == 0 && p == 0) ? 1 : pow(al, p); *h = pow(ah, p); }
        else { *l = ah > 0 ? pow(ah, p) : INFINITY; *h = al > 0 ? pow(al, p) : INFINITY; }
        return;
    }
    if (p == floor(p)) {
        if (p < 0 && ah >= 0) { *l = -INFINITY; *h = INFINITY; return; }
        double a = pow(al, p), b = pow(ah, p);
        *l = fmin(a, b); *h = fmax(a, b);
        if (ah >= 0) { *l = fmin(*l, 0); *h = fmax(*h, 0); }
        return;
    }
    *l = -INFINITY; *h = INFINITY;
}
static void isin(double l, double h, double *lo, double *hi) {
    const double PI = 3.141592653589793;
    if (!isfinite(l) || !isfinite(h) || h - l >= 2 * PI) { *lo = -1; *hi = 1; return; }
    double a = sin(l), b = sin(h);
    *lo = fmin(a, b); *hi = fmax(a, b);
    if (PI / 2 + 2 * PI * ceil((l - PI / 2) / (2 * PI)) <= h) *hi = 1;
    if (-PI / 2 + 2 * PI * ceil((l + PI / 2) / (2 * PI)) <= h) *lo = -1;
}
static inline int itrue(double l, double h) { return l > 0 || h < 0; }
static inline int ifalse(double l, double h) { return l == 0 && h == 0; }

/* Bounds of the program over counts in [xl, xh], volumes in [vl, vh], time in [tl, th] (compiler/ir.py run_interval). */
static void ieval(const Prog *p, const double *xl, const double *xh, const double *vl, const double *vh, const double *P,
                  double tl, double th, double *sl, double *sh, double *lo, double *hi) {
    const double PI = 3.141592653589793;
    int sp = 0;
    for (int k = 0; k < p->n; ++k) {
        const Op *o = &p->o[k];
        double l, h;
        switch (o->op) {
        case OP_N: sl[sp] = xl[o->i]; sh[sp++] = xh[o->i]; break;
        case OP_C: { double v = isnan(o->v) ? 0 : o->v; sl[sp] = sh[sp] = v; sp++; break; }
        case OP_P: sl[sp] = sh[sp] = P[o->i]; sp++; break;
        case OP_V: sl[sp] = vl[o->i]; sh[sp++] = vh[o->i]; break;
        case OP_T: sl[sp] = tl; sh[sp++] = th; break;
        case OP_NEG: l = sl[sp - 1]; sl[sp - 1] = -sh[sp - 1]; sh[sp - 1] = -l; break;
        case OP_EXP: sl[sp - 1] = exp(fmin(sl[sp - 1], 700)); sh[sp - 1] = sh[sp - 1] < 700 ? exp(sh[sp - 1]) : INFINITY; break;
        case OP_LOG: sl[sp - 1] = sl[sp - 1] > 0 ? log(sl[sp - 1]) : -INFINITY; sh[sp - 1] = sh[sp - 1] > 0 ? log(sh[sp - 1]) : -INFINITY; break;
        case OP_TANH: sl[sp - 1] = tanh(sl[sp - 1]); sh[sp - 1] = tanh(sh[sp - 1]); break;
        case OP_FLOOR: sl[sp - 1] = floor(sl[sp - 1]); sh[sp - 1] = floor(sh[sp - 1]); break;
        case OP_CEIL: sl[sp - 1] = ceil(sl[sp - 1]); sh[sp - 1] = ceil(sh[sp - 1]); break;
        case OP_ABS:
            l = sl[sp - 1]; h = sh[sp - 1];
            if (l >= 0) {} else if (h <= 0) { sl[sp - 1] = -h; sh[sp - 1] = -l; } else { sl[sp - 1] = 0; sh[sp - 1] = fmax(-l, h); }
            break;
        case OP_SIN: isin(sl[sp - 1], sh[sp - 1], &sl[sp - 1], &sh[sp - 1]); break;
        case OP_COS: isin(sl[sp - 1] + PI / 2, sh[sp - 1] + PI / 2, &sl[sp - 1], &sh[sp - 1]); break;
        case OP_TAN:
            l = sl[sp - 1]; h = sh[sp - 1];
            if (!isfinite(l) || !isfinite(h) || PI / 2 + PI * ceil((l - PI / 2) / PI) <= h) { sl[sp - 1] = -INFINITY; sh[sp - 1] = INFINITY; }
            else { sl[sp - 1] = tan(l); sh[sp - 1] = tan(h); }
            break;
        case OP_NOT:
            l = sl[sp - 1]; h = sh[sp - 1];
            if (itrue(l, h)) sl[sp - 1] = sh[sp - 1] = 0; else if (ifalse(l, h)) sl[sp - 1] = sh[sp - 1] = 1; else { sl[sp - 1] = 0; sh[sp - 1] = 1; }
            break;
        case OP_AND: case OP_OR: {
            int n = o->i, all_t = 1, all_f = 1, any_t = 0, any_f = 0;
            for (int q = sp - n; q < sp; ++q) {
                int t1 = itrue(sl[q], sh[q]), f1 = ifalse(sl[q], sh[q]);
                all_t &= t1; all_f &= f1; any_t |= t1; any_f |= f1;
            }
            sp -= n;
            if (o->op == OP_AND) { if (all_t) l = h = 1; else if (any_f) l = h = 0; else { l = 0; h = 1; } }
            else { if (any_t) l = h = 1; else if (all_f) l = h = 0; else { l = 0; h = 1; } }
            sl[sp] = l; sh[sp++] = h; break;
        }
        case OP_PW: {
            int n = o->i, base = sp - (2 * n + 1), done = 0;
            l = INFINITY; h = -INFINITY;
            for (int q = 0; q < n; ++q) {
                int v = base + 2 * q, c = v + 1;
                if (ifalse(sl[c], sh[c])) continue;
                l = fmin(l, sl[v]); h = fmax(h, sh[v]);
                if (itrue(sl[c], sh[c])) { done = 1; break; }
            }
            if (!done) { l = fmin(l, sl[sp - 1]); h = fmax(h, sh[sp - 1]); }
            sp = base; sl[sp] = l; sh[sp++] = h; break;
        }
        default: {
            double cl = sl[--sp], ch = sh[sp], al = sl[sp - 1], ah = sh[sp - 1];
            switch (o->op) {
            case OP_ADD: l = al + cl; h = ah + ch; break;
            case OP_SUB: l = al - ch; h = ah - cl; break;
            case OP_MUL: imul(al, ah, cl, ch, &l, &h); break;
            case OP_DIV:
                if (cl <= 0 && ch >= 0) { l = -INFINITY; h = INFINITY; } else imul(al, ah, 1 / ch, 1 / cl, &l, &h);
                break;
            case OP_POW:
                if (cl == ch) ipow(al, ah, cl, &l, &h);
                else if (al > 0) { double ll, lh; imul(log(al), log(ah), cl, ch, &ll, &lh); l = exp(ll); h = lh < 700 ? exp(lh) : INFINITY; }
                else { l = -INFINITY; h = INFINITY; }
                break;
            case OP_LT: case OP_LE: case OP_GT: case OP_GE: {
                if (o->op == OP_GT || o->op == OP_GE) { double q1 = al, q2 = ah; al = cl; ah = ch; cl = q1; ch = q2; }
                int strict = o->op == OP_LT || o->op == OP_GT;
                int yes = strict ? ah < cl : ah <= cl, no = strict ? al >= ch : al > ch;
                if (yes) l = h = 1; else if (no) l = h = 0; else { l = 0; h = 1; }
                break;
            }
            default: {   /* == / != */
                int eq = al == ah && ah == cl && cl == ch, apart = ah < cl || ch < al;
                if (eq) l = h = 1; else if (apart) l = h = 0; else { l = 0; h = 1; }
                if (o->op == OP_NE) { double q = l; l = 1 - h; h = 1 - q; }
            }
            }
            sl[sp - 1] = l; sh[sp - 1] = h;
        }
        }
    }
    *lo = sl[0]; *hi = sh[0];
}

/* ---- random numbers ---- */
typedef struct { uint64_t s[4]; int have; double g2; } Rng;
static inline uint64_t rotl(uint64_t v, int k) { return (v << k) | (v >> (64 - k)); }
static inline uint64_t nxt(Rng *g) {
    uint64_t *s = g->s, r = rotl(s[1] * 5, 7) * 9, t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45);
    return r;
}
static inline double unif(Rng *g) { return ((nxt(g) >> 11) + 0.5) * 0x1.0p-53; }
static double gauss(Rng *g) {
    if (g->have) { g->have = 0; return g->g2; }
    double u = unif(g), v = unif(g), r = sqrt(-2 * log(u));
    g->g2 = r * sin(6.283185307179586 * v); g->have = 1;
    return r * cos(6.283185307179586 * v);
}
static void seed_rng(Rng *g, uint64_t seed) {
    for (int i = 0; i < 4; ++i) {
        seed += 0x9E3779B97F4A7C15ull;
        uint64_t z = seed;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
        g->s[i] = z ^ (z >> 31);
    }
    g->have = 0;
}

typedef struct { int P; double *t; } Tree;
static void tree_init(Tree *T, int n) { T->P = 1; while (T->P < n) T->P <<= 1; T->t = calloc(2 * T->P, sizeof(double)); }
static inline void tree_set(Tree *T, int j, double v) {
    int n = T->P + j; T->t[n] = v;
    for (n >>= 1; n; n >>= 1) T->t[n] = T->t[2 * n] + T->t[2 * n + 1];
}
static inline int tree_pick(const Tree *T, double r) {
    int n = 1;
    while (n < T->P) { double l = T->t[2 * n]; if (r < l) n = 2 * n; else { r -= l; n = 2 * n + 1; } }
    return n - T->P;
}

typedef struct { long long slow_events, cand, steps, fast_evals, gauss, exits, parts, nfast_sum, negclamp, rebuilds, divisions, windows, events; } Cnt;

typedef struct {   /* per-thread work arrays */
    double *x, *lo, *hi, *alo, *d, *a;
    char *fast, *cont, *nfast, *ncont, *rb;
    int *flist, nf, *clist, nc;
    double *V, *vlo, *vhi, *tb, *tdiv, *P, tlo, thi;   /* volumes now and over the window; cell-cycle starts; parameters */
    double *sl, *sh, *rec, *ev;                        /* program stacks; this trajectory's grid record; event values */
    char *evp;                                         /* state-event triggers' last values */
    Tree tr;
} Work;

static void work_init(Work *w) {
    w->x = malloc(sizeof(double) * N); w->lo = malloc(sizeof(double) * N); w->hi = malloc(sizeof(double) * N);
    w->d = malloc(sizeof(double) * N);
    w->alo = malloc(sizeof(double) * M); w->a = malloc(sizeof(double) * M);
    w->fast = calloc(M, 1); w->cont = calloc(N, 1); w->flist = malloc(sizeof(int) * M);
    w->nfast = calloc(M, 1); w->ncont = calloc(N, 1); w->rb = calloc(M, 1); w->clist = malloc(sizeof(int) * N); w->nc = 0;
    w->V = malloc(sizeof(double) * NC); w->vlo = malloc(sizeof(double) * NC); w->vhi = malloc(sizeof(double) * NC);
    w->tb = malloc(sizeof(double) * NC); w->tdiv = malloc(sizeof(double) * NC);
    w->P = malloc(sizeof(double) * (NP + 1));
    w->sl = malloc(sizeof(double) * (MAXOPS + 2)); w->sh = malloc(sizeof(double) * (MAXOPS + 2));
    w->rec = malloc(sizeof(double) * G * K); w->ev = malloc(sizeof(double) * (N + NP + 1)); w->evp = calloc(NE + 1, 1);
    tree_init(&w->tr, M);
}

/* ---- volumes ---- */
static inline double vol_c(const Work *w, int c, double t) {
    const Comp *q = &CP[c];
    return q->kind == 1 ? q->size * exp(q->rate * (t - w->tb[c])) : q->kind == 2 ? q->size + q->rate * (t - w->tb[c]) : q->size;
}
static inline double tau_c(int c, double v) {   /* time since the cycle start at which V reaches v */
    const Comp *q = &CP[c];
    return q->kind == 1 ? log(v / q->size) / q->rate : (v - q->size) / q->rate;
}
static inline void set_vol(Work *w, double t) { if (NVARY) for (int c = 0; c < NC; ++c) if (CP[c].kind) w->V[c] = vol_c(w, c, t); }

/* ---- propensities ---- */
static inline double cnt_prod(const Rx *r, const double *x) {
    double a = r->c;
    for (int k = 0; k < r->nre; ++k) {
        double v = x[r->rs[k]]; int n = r->rn[k];
        if (n == 1) a *= v;
        else if (n == 2) a *= v * (v - 1) * 0.5;
        else { double b = 1; for (int q = 0; q < n; ++q) b *= (v - q) / (q + 1); a *= v < n ? 0 : b; }
    }
    return a > 0 ? a : 0;
}
static inline double scale(const Rx *r, const double *V, const double *P) {
    double f = 1;
    for (int k = 0; k < r->nsc; ++k) f *= pow(r->sk[k] ? P[r->si[k]] : V[r->si[k]], r->se[k]);
    return f;
}
/* the propensity at state x and time t (w->V must hold the volumes at t) */
static inline double prop(const Rx *r, const double *x, Work *w, double t) {
    if (r->isprog) { double a = peval(&r->pr, x, w->V, w->P, t, w->sl); return a > 0 ? a : 0; }
    return r->nsc ? cnt_prod(r, x) * scale(r, w->V, w->P) : cnt_prod(r, x);
}

static void interval(Work *w, int s) {
    double v = w->x[s], d = DELTA * v;
    if (w->cont[s]) { w->lo[s] = v - d; w->hi[s] = v + d; }
    else { w->lo[s] = v - floor(d); w->hi[s] = v + ceil(d); }   /* integer counts; width 0 at 0 */
    if (w->lo[s] < 0) w->lo[s] = 0;
}

static void bound(Work *w, int j) {
    const Rx *r = &R[j];
    if (w->fast[j]) { w->alo[j] = 0; tree_set(&w->tr, j, 0); return; }
    if (r->isprog) {
        double l, h;
        ieval(&r->pr, w->lo, w->hi, w->vlo, w->vhi, w->P, w->tlo, w->thi, w->sl, w->sh, &l, &h);
        if (!(h < INFINITY)) { fprintf(stderr, "hybrid: reaction %d: propensity unbounded over its intervals\n", j); exit(3); }
        w->alo[j] = l > 0 ? l : 0;
        tree_set(&w->tr, j, h > 0 ? h : 0);
        return;
    }
    double flo = 1, fhi = 1;
    for (int k = 0; k < r->nsc; ++k) {
        if (r->sk[k]) { double f = pow(w->P[r->si[k]], r->se[k]); flo *= f; fhi *= f; continue; }
        double f1 = pow(w->vlo[r->si[k]], r->se[k]), f2 = pow(w->vhi[r->si[k]], r->se[k]);
        flo *= fmin(f1, f2); fhi *= fmax(f1, f2);
    }
    w->alo[j] = cnt_prod(r, w->lo) * flo;
    tree_set(&w->tr, j, cnt_prod(r, w->hi) * fhi);
}

static void exit_species(Work *w, int s, Cnt *c) {
    c->exits++;
    interval(w, s);
    for (int q = dep_off[s]; q < dep_off[s + 1]; ++q) bound(w, dep[q]);
}

/* Re-decide the fast set. Incremental: only species whose role changed (or that were rounded back to integers)
   get new intervals, and only reactions whose fast flag changed or that read such a species get new bounds. */
static void partition(Work *w, double t, double tw, Cnt *c, int full) {
    c->parts++;
    char *nfast = w->nfast, *ncont = w->ncont, *rb = w->rb;
    memset(ncont, 0, N);
    int nf = 0;
    if (THETA > 0) set_vol(w, t);
    for (int j = 0; j < M; ++j) {
        int f = THETA > 0;
        for (int m = 0; f && m < R[j].nre; ++m) if (w->x[R[j].rs[m]] < THETA) f = 0;
        for (int m = 0; f && m < R[j].nnet; ++m) if (w->x[R[j].ns[m]] < THETA) f = 0;
        if (f && prop(&R[j], w->x, w, t) * tw < FMIN) f = 0;
        nfast[j] = (char)f;
        if (f) { w->flist[nf++] = j; for (int m = 0; m < R[j].nnet; ++m) ncont[R[j].ns[m]] = 1; }
    }
    w->nf = nf;
    memset(rb, full, M);
    for (int j = 0; j < M; ++j) if (nfast[j] != w->fast[j]) { w->fast[j] = nfast[j]; rb[j] = 1; }
    for (int i = 0; i < N; ++i) {
        int redo = full || ncont[i] != w->cont[i];
        w->cont[i] = ncont[i];
        if (!ncont[i]) { double r = floor(w->x[i] + 0.5); if (r != w->x[i]) { w->x[i] = r; redo = 1; } }   /* back to integers */
        if (!redo) continue;
        interval(w, i);
        for (int q = dep_off[i]; q < dep_off[i + 1]; ++q) rb[dep[q]] = 1;
    }
    for (int j = 0; j < M; ++j) if (rb[j]) { bound(w, j); c->rebuilds++; }
    w->nc = 0;
    for (int i = 0; i < N; ++i) if (w->cont[i]) w->clist[w->nc++] = i;
    c->nfast_sum += nf;
    if (TRACE) { int nc = 0; for (int i = 0; i < N; ++i) nc += w->cont[i]; fprintf(stderr, "part nf=%d ncont=%d\n", nf, nc); }
}

/* Integrate the fast part from *t toward tstop; returns the index of a continuous species that left its
   interval (the step that left it is kept, *t advanced), or -1 on reaching tstop. */
static int integrate(Work *w, double *t, double tstop, Rng *g, Cnt *c) {
    if (w->nf == 0) { *t = tstop; return -1; }
    while (*t < tstop) {
        double lam = 0;
        set_vol(w, *t);
        for (int q = 0; q < w->nc; ++q) w->d[w->clist[q]] = 0;
        for (int q = 0; q < w->nf; ++q) {
            int j = w->flist[q];
            double a = prop(&R[j], w->x, w, *t);
            w->a[j] = a;
            for (int m = 0; m < R[j].nnet; ++m) w->d[R[j].ns[m]] += R[j].nd[m] * a;
            for (int m = 0; m < R[j].nre; ++m) { double xv = w->x[R[j].rs[m]]; if (xv > 0) { double l = a * R[j].rn[m] / xv; if (l > lam) lam = l; } }
        }
        c->fast_evals += w->nf;
        double h = tstop - *t;
        if (lam > 0 && h > STAB / lam) h = STAB / lam;
        for (int q = 0; q < w->nc; ++q) {
            int i = w->clist[q];
            if (w->d[i] != 0) { double hh = EPSC * fmax(w->x[i], 1.0) / fabs(w->d[i]); if (hh < h) h = hh; }
        }
        for (int q = 0; q < w->nc; ++q) { int i = w->clist[q]; w->x[i] += w->d[i] * h; }
        if (MODE == 1) {
            for (int q = 0; q < w->nf; ++q) {
                int j = w->flist[q];
                double sd = sqrt(w->a[j] * h) * gauss(g);
                for (int m = 0; m < R[j].nnet; ++m) w->x[R[j].ns[m]] += R[j].nd[m] * sd;
            }
            c->gauss += w->nf;
        }
        *t += h; c->steps++;
        int ex = -1;
        for (int q = 0; q < w->nc; ++q) {
            int i = w->clist[q];
            if (w->x[i] < 0) { w->x[i] = 0; c->negclamp++; }
            if (w->x[i] < w->lo[i] || w->x[i] > w->hi[i]) { exit_species(w, i, c); ex = i; }   /* every one that left */
        }
        if (ex >= 0) return ex;
    }
    return -1;
}

/* Division of compartment k: its partitioned species go to Binomial(n, 1/2) (popcounts of random bits: exact),
   the kept ones stay; one daughter is followed and the volume law restarts at `reset`. */
static void divide(Work *w, int k, double t, Rng *g, Cnt *c) {
    c->divisions++;
    for (int i = 0; i < N; ++i) {
        if (scomp[i] != k || part[i]) continue;
        long long n = (long long)floor(w->x[i] + 0.5), m = 0;
        for (; n >= 64; n -= 64) m += __builtin_popcountll(nxt(g));
        if (n > 0) m += __builtin_popcountll(nxt(g) & ((1ull << n) - 1));
        w->x[i] = (double)m;
    }
    w->tb[k] = t - tau_c(k, CP[k].reset);
    w->tdiv[k] = w->tb[k] + tau_c(k, CP[k].at);
    w->V[k] = CP[k].reset;
}

/* ---- events and records ---- */
static void fire(Work *w, int e, double t, Cnt *c) {
    Ev *v = &EV[e];
    c->events++;
    set_vol(w, t);
    for (int a = 0; a < v->na; ++a) w->ev[a] = peval(&v->av[a], w->x, w->V, w->P, t, w->sl);
    for (int a = 0; a < v->na; ++a) {
        if (v->at[a] == 0) { double q = floor(w->ev[a] + 0.5); w->x[v->ai[a]] = q > 0 ? q : 0; }
        else w->P[v->ai[a]] = w->ev[a];
    }
}
static int check_state(Work *w, double t, Cnt *c) {   /* fires state events whose trigger turned true; 1 if any did */
    int any = 0;
    set_vol(w, t);
    for (int q = 0; q < NSE; ++q) {
        int e = SEV[q];
        char cur = peval(&EV[e].trig, w->x, w->V, w->P, t, w->sl) != 0;
        if (cur && !w->evp[e]) { fire(w, e, t, c); any = 1; set_vol(w, t); }
        w->evp[e] = cur;
    }
    return any;
}
static void record(Work *w, int gi, double t) {
    double *r = w->rec + (size_t)gi * K;
    for (int i = 0; i < N; ++i) r[i] = w->x[i];
    if (NO) { set_vol(w, t); for (int o = 0; o < NO; ++o) r[N + o] = peval(&OB[o], w->x, w->V, w->P, t, w->sl); }
}

/* the end of the bound window that starts at t, at most `hard` (the next grid time, time event or T) */
static double window_end(Work *w, double t, double hard, double T) {
    double we = hard;
    if (TDEP) we = fmin(we, t + TWIN * T);
    for (int c = 0; c < NC; ++c) {
        if (!CP[c].kind) continue;
        double dt = CP[c].kind == 1 ? log1p(DV) / fabs(CP[c].rate) : DV * vol_c(w, c, t) / fabs(CP[c].rate);
        we = fmin(we, t + dt);
        if (CP[c].at > 0) we = fmin(we, w->tdiv[c]);
    }
    return we;
}

static void run_traj(double T, Rng *g, Work *w, Cnt *c) {
    for (int i = 0; i < N; ++i) w->x[i] = x0[i];
    for (int k = 0; k < NP; ++k) w->P[k] = P0[k];
    for (int k = 0; k < NC; ++k) {
        w->tb[k] = 0; w->V[k] = w->vlo[k] = w->vhi[k] = CP[k].size;
        w->tdiv[k] = CP[k].at > 0 ? tau_c(k, CP[k].at) : INFINITY;
    }
    w->tlo = w->thi = 0;
    double t = 0, dp = T / NPART, next_part = 0, warm = T * 1e-5;   /* geometric warm-up: T*1e-5, doubling to T/NPART */
    double wend = 0;
    int full = 1, gi = 0, ti = 0;
    memset(w->fast, 0, M); memset(w->cont, 0, N);
    for (int q = 0; q < NSE; ++q) w->evp[SEV[q]] = (char)EV[SEV[q]].init;
    if (NSE) check_state(w, 0, c);
    while (gi < G && grid[gi] <= 0) record(w, gi++, 0);
    for (;;) {
        int hard = 0;
        for (int k = 0; k < NC; ++k) if (t >= w->tdiv[k]) { divide(w, k, t, g, c); hard = 1; }
        while (ti < NTE && EV[TEV[ti]].t <= t && t < T) { fire(w, TEV[ti++], t, c); hard = 1; }
        if (hard) { if (NSE) check_state(w, t, c); full = 1; next_part = t; wend = t; }
        while (gi < G - 1 && grid[gi] <= t) record(w, gi++, t);
        double tnext = T;                                   /* the next grid time, time event or division */
        if (gi < G - 1) tnext = fmin(tnext, grid[gi]);
        if (ti < NTE) tnext = fmin(tnext, EV[TEV[ti]].t);
        for (int k = 0; k < NC; ++k) tnext = fmin(tnext, w->tdiv[k]);
        int refresh = 0;
        if (WIN && t >= wend) {   /* new bound window: volumes and time over [t, wend] */
            wend = window_end(w, t, tnext, T);
            for (int k = 0; k < NC; ++k) {
                if (!CP[k].kind) continue;
                double v1 = vol_c(w, k, t), v2 = vol_c(w, k, wend);
                w->V[k] = v1; w->vlo[k] = fmin(v1, v2); w->vhi[k] = fmax(v1, v2);
            }
            w->tlo = t; w->thi = wend;
            refresh = 1; c->windows++;
        }
        if (t >= next_part) {
            partition(w, t, T / 100, c, full); full = 0;
            if (warm < dp) { next_part += warm; warm *= 2; } else next_part += dp;
        }
        if (refresh)   /* volume- and time-dependent bounds */
            for (int j = 0; j < M; ++j) if (R[j].vt && !w->fast[j]) { bound(w, j); c->rebuilds++; }
        double nb = fmin(next_part, WIN ? wend : INFINITY);
        if (tnext < T) nb = fmin(nb, tnext);
        double A = w->tr.t[1];
        double tc = A > 0 ? t - log(unif(g)) / A : INFINITY;
        double tstop = fmin(fmin(tc, nb), T);
        if (integrate(w, &t, tstop, g, c) >= 0) continue;   /* an exit rebuilt the bounds: new candidate */
        t = tstop;
        if (tstop >= T && tc >= T) break;
        if (tc > nb) continue;                                /* window, repartition, grid time, event or division first */
        c->cand++;
        int j = tree_pick(&w->tr, unif(g) * A);
        double ahi = w->tr.t[w->tr.P + j], u = unif(g) * ahi;
        if (u > w->alo[j]) {
            set_vol(w, t);
            if (u > prop(&R[j], w->x, w, t)) continue;
        }
        c->slow_events++;
        for (int m = 0; m < R[j].nnet; ++m) {
            int s = R[j].ns[m];
            w->x[s] += R[j].nd[m];
            if (w->x[s] < 0) { w->x[s] = 0; c->negclamp++; }
            if (w->x[s] < w->lo[s] || w->x[s] > w->hi[s]) exit_species(w, s, c);
        }
        if (NSE && check_state(w, t, c)) { full = 1; next_part = t; }
    }
    while (ti < NTE && EV[TEV[ti]].t <= T) fire(w, TEV[ti++], T, c);
    while (gi < G) record(w, gi++, T);
}

int main(int argc, char **argv) {
    if (argc < 9) die("usage: hybrid MODEL.txt T NTRAJ SEED THETA FMIN NPART MODE [DELTA] [EPSC] [STAB] [THREADS]");
    TRACE = getenv("HYBRID_TRACE") != NULL;
    if (getenv("HYBRID_GROWTH")) GROW = atof(getenv("HYBRID_GROWTH"));
    if (getenv("HYBRID_DIVIDE")) DIVIDE = atoi(getenv("HYBRID_DIVIDE"));
    if (getenv("HYBRID_DV")) DV = atof(getenv("HYBRID_DV"));
    if (getenv("HYBRID_TWIN")) TWIN = atof(getenv("HYBRID_TWIN"));
    load(argv[1]);
    double T = atof(argv[2]); int NT = atoi(argv[3]); uint64_t seed = strtoull(argv[4], NULL, 10);
    if (!NEWFMT) grid[0] = T;
    else if (fabs(grid[G - 1] - T) > 1e-9 * fmax(1, T)) die("the output grid must end at T");
    THETA = atof(argv[5]); FMIN = atof(argv[6]); NPART = atoi(argv[7]); MODE = atoi(argv[8]);
    if (argc > 9) DELTA = atof(argv[9]);
    if (argc > 10) EPSC = atof(argv[10]);
    if (argc > 11) STAB = atof(argv[11]);
#ifdef _OPENMP
    if (argc > 12) omp_set_num_threads(atoi(argv[12]));
    double w0 = omp_get_wtime();
#endif
    int GK = G * K;
    double *sum = calloc(N, sizeof(double)), *sq = calloc(N, sizeof(double));
    int MB = mom_batches();
    Mom *mom = mom_new(MB * GK);
    Cnt tot = {0};
    #pragma omp parallel
    {
        Work w; work_init(&w);
        double *ls = calloc(N, sizeof(double)), *lq = calloc(N, sizeof(double));
        Mom *lm = mom_new(MB * GK);
        Cnt c = {0};
        #pragma omp for schedule(dynamic, 1)
        for (int k = 0; k < NT; ++k) {
            Rng g; seed_rng(&g, seed * 1000003ull + (uint64_t)k);
            run_traj(T, &g, &w, &c);
            const double *last = w.rec + (size_t)(G - 1) * K;
            for (int i = 0; i < N; ++i) { ls[i] += last[i]; lq[i] += last[i] * last[i]; }
            for (int i = 0; i < GK; ++i) mom_add(&lm[(size_t)(k % MB) * GK + i], w.rec[i]);
        }
        #pragma omp critical
        {
            for (int i = 0; i < N; ++i) { sum[i] += ls[i]; sq[i] += lq[i]; }
            mom_merge_all(mom, lm, MB * GK);
            tot.slow_events += c.slow_events; tot.cand += c.cand; tot.steps += c.steps; tot.fast_evals += c.fast_evals;
            tot.gauss += c.gauss; tot.exits += c.exits; tot.parts += c.parts; tot.nfast_sum += c.nfast_sum; tot.negclamp += c.negclamp;
            tot.rebuilds += c.rebuilds; tot.divisions += c.divisions; tot.windows += c.windows; tot.events += c.events;
        }
    }
    double wall = 0;
#ifdef _OPENMP
    wall = omp_get_wtime() - w0;
#endif
    printf("{\"M\":%d,\"N\":%d,\"T\":%g,\"trajectories\":%d,\"theta\":%g,\"fmin\":%g,\"npart\":%d,\"mode\":\"%s\",\"delta\":%g,\"epsc\":%g,\"stab\":%g,\"wall_s\":%.3f,"
           "\"slow_events_per_traj\":%.6g,\"candidates_per_traj\":%.6g,\"steps_per_traj\":%.6g,\"fast_evals_per_traj\":%.6g,\"gauss_per_traj\":%.6g,"
           "\"exits_per_traj\":%.6g,\"avg_fast_reactions\":%.4g,\"negative_clamps\":%lld,\"partitions_per_traj\":%.4g,\"bound_rebuilds_per_traj\":%.6g,\"growth\":%g,\"divide\":%d,\"divisions_per_traj\":%.4g,\"windows_per_traj\":%.6g,"
           "\"model_events_per_traj\":%.6g,\"grid\":%d,\"values\":%d,\"mean\":[",
           M, N, T, NT, THETA, FMIN, NPART, MODE ? "cle" : "ode", DELTA, EPSC, STAB, wall, (double)tot.slow_events / NT, (double)tot.cand / NT,
           (double)tot.steps / NT, (double)tot.fast_evals / NT, (double)tot.gauss / NT, (double)tot.exits / NT,
           tot.parts ? (double)tot.nfast_sum / tot.parts : 0, tot.negclamp, (double)tot.parts / NT, (double)tot.rebuilds / NT,
           GROW, DIVIDE, (double)tot.divisions / NT, (double)tot.windows / NT, (double)tot.events / NT, G, K);
    for (int i = 0; i < N; ++i) printf("%s%.8g", i ? "," : "", sum[i] / NT);
    printf("],\"var\":[");
    for (int i = 0; i < N; ++i) { double m = sum[i] / NT; printf("%s%.8g", i ? "," : "", sq[i] / NT - m * m); }
    printf("]");
    if (mom_wanted()) mom_print_b(stdout, mom, GK, MB);
    printf("}\n");
    return 0;
}
