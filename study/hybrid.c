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
 * Model IR v3 (W3b): `ssair 2` adds real initial amounts and species/parameter rate rules.
 * Only THETA 0 and MODE 0/1 are accepted. The solver in hybrid_ode.h integrates the total
 * stochastic propensity as an additional state to locate the next firing.
 *
 * Model IR v2 (docs/work_plan.md W3): MODEL.txt may also be in the `ssair 1` format of compiler/ir.py to_text:
 * compartments with constant, exponential or linear volume laws and division (binomial, or kept for replicated
 * species), mass action of any order with volume and parameter scales, rate laws as stack programs (rational,
 * general, time-dependent), time and state events, observables, and an output grid (moments at every grid time,
 * grid-time major, species then observables). RSSA bounds of a program come from interval arithmetic over the
 * species' fluctuation intervals, the window's volume range and, for laws that read t, the window's time range
 * (windows of at most T/100, env HYBRID_TWIN as a fraction of T), so thinning stays exact. State events are
 * checked after every slow event and at every window end; a trigger that reads t or a varying volume (clock
 * parameters, forcing) is also searched for its first crossing over every step (interval subdivision with the
 * same interval arithmetic, to 1e-13 relative; with RSSA the state is fixed over the step, so the crossing is
 * exact; the pending candidate is dropped, memoryless). After an event fires its trigger is re-read with the new
 * values, so it re-arms at once if now false, and events its assignments trigger fire in cascade. Event
 * assignments may draw random numbers (SBML distrib: 12 families, optionally truncated to [lo, hi] by rejection);
 * species no reaction reads or changes keep real values, others are rounded. In the old format the env growth
 * below still applies.
 *
 * MODE 2: adaptive explicit tau-leaping (Cao, Gillespie, Petzold 2006, as study/tauleap.c) on the same model layer
 * (the tauleap_cpu engine's path for models that are not plain): EPSC is eps, STAB > 0 caps tau at STAB / lambda.
 * g_i for mass action of any order (n the order, m the copies of species i: n (1 + (m - 1)/(x - m + 1)), at least
 * Cao's value) and, for rate-law programs, the propensity's finite-difference elasticity in each species it reads;
 * tau is also capped at a relative volume change eps, at T/100 for laws that read t, and stops at grid times, time
 * events and divisions; a continuous trigger's crossing for the state at the start of a leap shortens it, so the
 * event fires on time; state events are checked after every leap and exact step. Critical reactions (fewer than
 * 10 firings left), exact steps when tau < 10 / a0, and halving on a negative count follow study/tauleap.c.
 *
 * MODE 3: operator splitting of a lattice (docs/work_plan.md W6, R6; compiler/lattice.py): the reactions listed
 * on the model's `hops` line are diffusion, done in Strang steps D(h/2) R(h) D(h/2) of length at most EPSC (the
 * split step dt), cut at grid times, time events, divisions and T; at a step boundary the previous step's second
 * diffusion half comes first, then divisions, time events, state events and grid records, then the next step's
 * first half (stage0/cuda/ssa_ir.cu does the same). As in study/spatial_os.c: per source species, the molecules
 * that leave are Binomial(n, sum q_l) with the per-link probability q_l = 1 - exp(-k_l h) (k_l at the step's
 * start, with its volume scale), split among the links by sequential binomials; the other reactions run exact
 * (the RSSA path with THETA 0, so every IR feature still works inside the voxels; a state event fires at its time
 * within a step). The binomial is
 * spatial_os.c's (exact up to a mean of 40, normal approximation above it, counted).
 *
 * Usage: hybrid MODEL.txt T NTRAJ SEED THETA FMIN NPART MODE [DELTA 0.1] [EPSC 0.005] [STAB 0.01] [THREADS] [SPLIT_LEVELS 0]
 *   (EPSC 0.02 / STAB 0.05 biased BCR means by up to 5 sigma at THETA 100; 0.005 / 0.01 did not)
 *   MODEL.txt as for netstat.c. Output JSON: mean and variance at T, slow events, candidates, continuous
 *   steps, fast propensity evaluations, Gaussian draws, exits, average number of fast reactions, partitions and
 *   bound rebuilds per trajectory. HYBRID_TRACE=1 prints the fast-set size at every partition to stderr.
 */
#include <limits.h>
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
       OP_PW, OP_DRAW, NOPS };
typedef struct { int op, i; double v; } Op;
typedef struct { int n; Op *o; } Prog;

typedef struct {
    int nre, *rs, *rn, nnet, *ns, *nd, ord; double c;   /* reactants (programs: the species they read, rn 1) */
    int nsc, *sk, *si; double *se;                      /* scales: kind 0 volume of compartment si, 1 parameter si */
    int isprog; Prog pr;
    int vt;                                             /* bound depends on a varying volume or on t */
} Rx;
typedef struct { double size, rate, at, reset; int kind; } Comp;    /* kind 0 constant, 1 exponential, 2 linear */
typedef struct { int kind; double t; Prog trig; int init, na, *at, *ai; Prog *av; int cont; } Ev;

typedef struct { int param, i; Prog rhs; } RateRule;
static int NR;
static RateRule *RULE;
static double *x0;
static int M, N, NC = 1, NP = 0, NE = 0, NO = 0, G = 1, K, *dep_off, *dep, *scomp, *part, MAXOPS = 1;
static int NVARY = 0, TDEP = 0, WIN = 0, NTE = 0, NSE = 0, *TEV, *SEV, NEWFMT = 0, NCT = 0;
static char *FREE;   /* species no reaction reads or changes: events may set real values */
static Rx *R;
static Comp *CP;
static double *P0, *grid;
static Ev *EV;
static Prog *OB;
static double THETA, FMIN, DELTA = 0.1, EPSC = 0.005, STAB = 0.01, TWIN = 0.01;
static int NPART, MODE, TRACE;
static int SPLIT_LEVELS;
static int NH = 0, *ISHOP, *HS_OFF, *HS, NHS = 0, *HSRC;   /* MODE 3: hops; grouped by source species */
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
    if (NEWFMT == 2 && p->n <= 0) die("empty rate rule model program");
    p->o = malloc(sizeof(Op) * (p->n + 1));
    int depth = 0;
    for (int k = 0; k < p->n; ++k) {
        int op = inum(f); double a = num(f);
        if (op < 0 || op >= NOPS) die("bad opcode");
        if (NEWFMT == 2) {
            if ((op != OP_C && (!(a >= 0) || a > INT_MAX || a != floor(a))) ||
                (op == OP_N && a >= N) || (op == OP_V && a >= NC) || (op == OP_P && a >= NP) || op == OP_DRAW)
                die("invalid read or random draw in ssair 2 program");
            double nargs = op <= OP_T ? 0 : op == OP_PW ? 2 * a + 1 : (op == OP_AND || op == OP_OR) ? a :
                           (op >= OP_NEG && op <= OP_NOT) ? 1 : 2;
            if (depth < nargs) die("stack underflow in ssair 2 program");
            depth += 1 - (int)nargs;
        }
        p->o[k].op = op; p->o[k].v = a; p->o[k].i = op == OP_C ? 0 : (int)a;
    }
    if (NEWFMT == 2 && depth != 1) die("invalid stack size in ssair 2 program");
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
    FREE = malloc(N + 1);
    memset(FREE, 1, N + 1);
    for (int j = 0; j < M; ++j) {
        for (int k = 0; k < R[j].nre; ++k) FREE[R[j].rs[k]] = 0;
        for (int k = 0; k < R[j].nnet; ++k) FREE[R[j].ns[k]] = 0;
    }
    for (int q = 0; q < NSE; ++q) {
        Ev *v = &EV[SEV[q]];
        for (int k = 0; k < v->trig.n; ++k)
            if (v->trig.o[k].op == OP_T || (v->trig.o[k].op == OP_V && CP[v->trig.o[k].i].kind)) v->cont = 1;
        NCT += v->cont;
    }
}

static void load_old(FILE *f) {
    if (fscanf(f, "%d %d", &M, &N) != 2) die("bad header");
    x0 = malloc(sizeof(double) * N);
    for (int i = 0; i < N; ++i) { int v; if (fscanf(f, "%d", &v) != 1) die("bad x0"); x0[i] = v; }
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

static void check_smooth(const Prog *p) {
    for (int k = 0; k < p->n; ++k)
        if (p->o[k].op > OP_TANH || !isfinite(p->o[k].v)) die("rate rules need smooth deterministic programs");
}

static void load_rules(FILE *f) {
    char tag[16];
    if (fscanf(f, "%15s", tag) != 1 || strcmp(tag, "rules")) die("missing ssair 2 rate rules");
    NR = inum(f);
    if (NR <= 0 || NR > N + NP) die("invalid number of rate rules");
    RULE = calloc(NR, sizeof(RateRule));
    char *driven = calloc(N + NP, 1);
    for (int q = 0; q < NR; ++q) {
        RateRule *r = &RULE[q];
        r->param = inum(f); r->i = inum(f);
        if ((r->param != 0 && r->param != 1) || r->i < 0 || r->i >= (r->param ? NP : N))
            die("invalid rate rule target");
        int key = (r->param ? N : 0) + r->i;
        if (driven[key]) die("duplicate rate rule target");
        driven[key] = 1;
        read_prog(f, &r->rhs);
        check_smooth(&r->rhs);
    }
    if (fscanf(f, "%15s", tag) == 1) die("unexpected data after rate rules");
    for (int i = 0; i < N; ++i)
        if (!isfinite(x0[i]) || x0[i] < 0 || (!driven[i] && x0[i] != floor(x0[i]))) die("invalid initial amount");
    for (int i = 0; i < NP; ++i) if (!isfinite(P0[i])) die("invalid initial parameter");
    for (int j = 0; j < M; ++j) {
        Rx *r = &R[j];
        for (int k = 0; k < r->nnet; ++k)
            if (r->ns[k] < 0 || r->ns[k] >= N || (driven[r->ns[k]] && r->nd[k])) die("invalid jump target");
        if (r->isprog) check_smooth(&r->pr);
        else {
            if (!isfinite(r->c) || r->c < 0) die("invalid mass-action coefficient");
            for (int k = 0; k < r->nre; ++k)
                if (r->rs[k] < 0 || r->rs[k] >= N || driven[r->rs[k]]) die("invalid integer reactant");
            for (int k = 0; k < r->nsc; ++k)
                if (r->si[k] < 0 || r->si[k] >= (r->sk[k] ? NP : NC)) die("invalid scale");
        }
    }
    free(driven);
}

static void load_new(FILE *f) {
    char tag[16];
    if (fscanf(f, "%15s", tag) != 1 || (strcmp(tag, "1") && strcmp(tag, "2"))) die("ssair version");
    NEWFMT = atoi(tag);
    N = inum(f); M = inum(f); NC = inum(f); NP = inum(f); NE = inum(f); NO = inum(f); G = inum(f);
    if (G < 1 || NC < (NEWFMT == 2 ? 0 : 1) || N < 0 || M < 0 || NP < 0 || NO < 0) die("bad ssair header");
    if (NEWFMT == 2 && NE) die("rate rules with events are unsupported");
    x0 = malloc(sizeof(double) * N); scomp = malloc(sizeof(int) * N); part = malloc(sizeof(int) * N);
    for (int i = 0; i < N; ++i) x0[i] = NEWFMT == 2 ? num(f) : inum(f);
    for (int i = 0; i < N; ++i) scomp[i] = inum(f);
    for (int i = 0; i < N; ++i) part[i] = inum(f);
    grid = malloc(sizeof(double) * G);
    for (int g = 0; g < G; ++g) grid[g] = num(f);
    if (NEWFMT == 2) for (int g = 0; g < G; ++g)
        if (!isfinite(grid[g]) || grid[g] < 0 || (g && grid[g] < grid[g-1])) die("invalid rate rule output grid");
    CP = calloc(NC, sizeof(Comp));
    for (int c = 0; c < NC; ++c) {
        CP[c].size = num(f); CP[c].kind = inum(f); CP[c].rate = num(f); CP[c].at = num(f); CP[c].reset = num(f);
        if (NEWFMT == 2 && (CP[c].kind || CP[c].at || !isfinite(CP[c].size) || CP[c].size <= 0))
            die("rate rules require fixed positive volumes without division");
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
    if (NEWFMT == 2) { load_rules(f); return; }
    ISHOP = calloc(M + 1, sizeof(int));
    char key[16];
    if (fscanf(f, "%15s", key) == 1 && !strcmp(key, "hops")) {
        NH = inum(f);
        for (int q = 0; q < NH; ++q) {
            int j = inum(f);
            if (j < 0 || j >= M || R[j].isprog || R[j].nre != 1 || R[j].rn[0] != 1) die("a hop must be first-order mass action");
            ISHOP[j] = 1;
        }
    }
}

/* MODE 3: the hops grouped by source species (HSRC[g] the species, HS[HS_OFF[g] ..] its hops, in reaction order) */
static void hop_groups(void) {
    HSRC = malloc(sizeof(int) * (N + 1)); HS_OFF = calloc(N + 2, sizeof(int)); HS = malloc(sizeof(int) * (M + 1));
    int *first = malloc(sizeof(int) * N), *cnt = calloc(N, sizeof(int));
    for (int i = 0; i < N; ++i) first[i] = -1;
    for (int j = 0; j < M; ++j) if (ISHOP[j]) cnt[R[j].rs[0]]++;
    int at = 0;
    for (int i = 0; i < N; ++i) if (cnt[i]) { first[i] = NHS; HSRC[NHS] = i; HS_OFF[NHS] = at; at += cnt[i]; NHS++; }
    HS_OFF[NHS] = at;
    int *fill = calloc(N, sizeof(int));
    for (int j = 0; j < M; ++j) if (ISHOP[j]) { int i = R[j].rs[0]; HS[HS_OFF[first[i]] + fill[i]++] = j; }
    free(first); free(cnt); free(fill);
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
struct Rng_;
static double draw_dist(struct Rng_ *g, int kind, int n, const double *a);
static __thread struct Rng_ *DRNG;   /* the trajectory's generator, for draws in event assignments */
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
        case OP_DRAW: {
            int n = o->i % 8;
            sp -= n;
            s[sp] = DRNG ? draw_dist(DRNG, o->i / 8, n, &s[sp]) : NAN; sp++;
            break;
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
        case OP_DRAW: sp -= o->i % 8; sl[sp] = -INFINITY; sh[sp++] = INFINITY; break;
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
typedef struct Rng_ { uint64_t s[4]; int have; double g2; } Rng;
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

/* ---- random draws (SBML distrib; compiler/ir.py DISTS order and dist_args) ---- */
static double gamma_d(Rng *g, double k) {   /* Marsaglia-Tsang; k < 1 by the u^(1/k) boost */
    if (k < 1) { double u = unif(g); return gamma_d(g, k + 1) * pow(u, 1 / k); }
    double d = k - 1.0 / 3, c = 1 / sqrt(9 * d);
    for (;;) {
        double z, v;
        do { z = gauss(g); v = 1 + c * z; } while (v <= 0);
        v = v * v * v;
        double u = unif(g);
        if (u < 1 - 0.0331 * z * z * z * z || log(u) < 0.5 * z * z + d * (1 - v + log(v))) return d * v;
    }
}
static double binom_d(Rng *g, double n, double p) {   /* Knuth 3.4.1: beta splitting down to small n, then trials */
    double k = 0;
    n = floor(n + 0.5);
    while (n > 64) {
        double a = 1 + floor(n / 2), b = n + 1 - a, ga = gamma_d(g, a), X = ga / (ga + gamma_d(g, b));
        if (X >= p) { n = a - 1; p = p / X; } else { k += a; n = b - 1; p = (p - X) / (1 - X); }
    }
    for (int i = 0; i < (int)n; ++i) k += unif(g) < p;
    return k;
}
static double pois_d(Rng *g, double mu) {   /* Knuth 3.4.1: gamma splitting, then the product method */
    double k = 0;
    while (mu > 16) {
        double m = floor(7 * mu / 8), X = gamma_d(g, m);
        if (X < mu) { k += m; mu -= X; } else return k + binom_d(g, m - 1, mu / X);
    }
    double L = exp(-mu), q = 1;
    int j = -1;
    do { ++j; q *= unif(g); } while (q > L);
    return k + j;
}
static double draw_dist(Rng *g, int kind, int n, const double *a) {
    static const int arity[12] = {2, 2, 1, 2, 1, 2, 1, 1, 1, 2, 2, 2};
    double q[2], lo = -INFINITY, hi = INFINITY;
    if (kind < 0 || kind > 11) return NAN;
    int k = arity[kind];
    if (n == 1 && k == 2 && (kind == 5 || kind == 9)) { q[0] = 0; q[1] = a[0]; }   /* cauchy(scale), laplace(scale) */
    else if (n == k) { q[0] = a[0]; q[1] = k > 1 ? a[1] : 0; }
    else if (n == k + 2) { q[0] = a[0]; q[1] = k > 1 ? a[1] : 0; lo = a[k]; hi = a[k + 1]; }
    else return NAN;
    for (long it = 0; it < 10000000; ++it) {
        double v, u;
        switch (kind) {
        case 0: v = q[0] + q[1] * gauss(g); break;                                    /* normal(mean, sd) */
        case 1: v = q[0] + (q[1] - q[0]) * unif(g); break;                            /* uniform(a, b) */
        case 2: v = -log(unif(g)) / q[0]; break;                                      /* exponential(rate) */
        case 3: v = q[1] * gamma_d(g, q[0]); break;                                   /* gamma(shape, scale) */
        case 4: v = pois_d(g, q[0]); break;                                           /* poisson(rate) */
        case 5: v = q[0] + q[1] * tan(3.141592653589793 * (unif(g) - 0.5)); break;    /* cauchy(location, scale) */
        case 6: v = 2 * gamma_d(g, q[0] / 2); break;                                  /* chisquare(dof) */
        case 7: v = q[0] * sqrt(-2 * log(unif(g))); break;                            /* rayleigh(scale) */
        case 8: v = unif(g) < q[0]; break;                                            /* bernoulli(p) */
        case 9: u = unif(g) - 0.5; v = q[0] - q[1] * (u < 0 ? -1 : 1) * log(1 - 2 * fabs(u)); break;   /* laplace */
        case 10: v = exp(q[0] + q[1] * gauss(g)); break;                              /* lognormal(mu, sigma) */
        default: v = binom_d(g, q[0], q[1]); break;                                   /* binomial(n, p) */
        }
        if (v >= lo && v <= hi) return v;
    }
    return NAN;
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

typedef struct { long long slow_events, cand, steps, fast_evals, gauss, exits, parts, nfast_sum, negclamp, rebuilds, divisions, windows, events, hops, draws, normal; } Cnt;

typedef struct {   /* per-thread work arrays */
    double *x, *lo, *hi, *alo, *d, *a, *ode;
    char *fast, *cont, *nfast, *ncont, *rb;
    int *flist, nf, *clist, nc;
    double *V, *vlo, *vhi, *tb, *tdiv, *P, tlo, thi;   /* volumes now and over the window; cell-cycle starts; parameters */
    double *sl, *sh, *rec, *ev;                        /* program stacks; this trajectory's grid record; event values */
    double *cvl, *cvh;                                 /* volumes for the crossing search */
    double *tmu, *tsg, *txn, *tgs; char *tcrit;        /* tau-leaping (MODE 2) */
    char *evp;                                         /* state-event triggers' last values */
    Tree tr;
} Work;

static void work_init(Work *w) {
    if (NR) w->ode = malloc(sizeof(double) * 10 * (NR + 1));
    w->x = malloc(sizeof(double) * N); w->lo = malloc(sizeof(double) * N); w->hi = malloc(sizeof(double) * N);
    w->d = malloc(sizeof(double) * N);
    w->alo = malloc(sizeof(double) * M); w->a = malloc(sizeof(double) * M);
    w->fast = calloc(M, 1); w->cont = calloc(N, 1); w->flist = malloc(sizeof(int) * M);
    w->nfast = calloc(M, 1); w->ncont = calloc(N, 1); w->rb = calloc(M, 1); w->clist = malloc(sizeof(int) * N); w->nc = 0;
    w->V = malloc(sizeof(double) * NC); w->vlo = malloc(sizeof(double) * NC); w->vhi = malloc(sizeof(double) * NC);
    w->tb = malloc(sizeof(double) * NC); w->tdiv = malloc(sizeof(double) * NC);
    w->cvl = malloc(sizeof(double) * NC); w->cvh = malloc(sizeof(double) * NC);
    w->tmu = malloc(sizeof(double) * N); w->tsg = malloc(sizeof(double) * N); w->txn = malloc(sizeof(double) * N);
    w->tgs = malloc(sizeof(double) * N); w->tcrit = calloc(M + 1, 1);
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
    if (w->fast[j] || (MODE == 3 && ISHOP[j])) { w->alo[j] = 0; tree_set(&w->tr, j, 0); return; }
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
        if (!ncont[i] && !FREE[i]) { double r = floor(w->x[i] + 0.5); if (r != w->x[i]) { w->x[i] = r; redo = 1; } }   /* back to integers */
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
        if (v->at[a] == 0) {
            int i = v->ai[a];
            if (FREE[i]) w->x[i] = w->ev[a];
            else { double q = floor(w->ev[a] + 0.5); w->x[i] = q > 0 ? q : 0; }
        }
        else w->P[v->ai[a]] = w->ev[a];
    }
}
static int check_state(Work *w, double t, Cnt *c) {   /* fires state events whose trigger turned true, in cascade; 1 if any did */
    int any = 0;
    for (int round = 0; round < 1000; ++round) {
        int fired = 0;
        set_vol(w, t);
        for (int q = 0; q < NSE; ++q) {
            int e = SEV[q];
            char cur = peval(&EV[e].trig, w->x, w->V, w->P, t, w->sl) != 0;
            if (cur && !w->evp[e]) {
                fire(w, e, t, c); fired = any = 1; set_vol(w, t);
                cur = peval(&EV[e].trig, w->x, w->V, w->P, t, w->sl) != 0;   /* re-armed at once if now false */
            }
            w->evp[e] = cur;
        }
        if (!fired) break;
    }
    return any;
}

/* Earliest time in (a, b] where the trigger's truth differs from cur, the state fixed (INFINITY if none):
   interval subdivision, earliest half first, to 1e-13 relative. */
static void cross_vols(Work *w, double lo, double hi) {
    for (int k = 0; k < NC; ++k) {
        if (!CP[k].kind) { w->cvl[k] = w->cvh[k] = CP[k].size; continue; }
        double v1 = vol_c(w, k, lo), v2 = vol_c(w, k, hi);
        w->cvl[k] = fmin(v1, v2); w->cvh[k] = fmax(v1, v2);
    }
}
static double first_change(Work *w, const Prog *p, int cur, double a, double b) {
    double sa[512], sb[512];
    int top = 1, budget = 4000;
    sa[0] = a; sb[0] = b;
    while (top && budget-- > 0) {
        --top;
        double lo = sa[top], hi = sb[top], l, h;
        cross_vols(w, lo, hi);
        ieval(p, w->x, w->x, w->cvl, w->cvh, w->P, lo, hi, w->sl, w->sh, &l, &h);
        if (cur ? itrue(l, h) : ifalse(l, h)) continue;
        if (hi - lo <= 1e-13 * fmax(1.0, fabs(hi)) || top > 508) {
            cross_vols(w, hi, hi);
            if ((peval(p, w->x, w->cvl, w->P, hi, w->sl) != 0) != cur) return hi;
            continue;
        }
        double mid = 0.5 * (lo + hi);
        sa[top] = mid; sb[top++] = hi;
        sa[top] = lo; sb[top++] = mid;
    }
    if (budget <= 0) { cross_vols(w, b, b); if ((peval(p, w->x, w->cvl, w->P, b, w->sl) != 0) != cur) return b; }
    return INFINITY;
}
static double crossing(Work *w, double a, double b) {
    double best = INFINITY;
    for (int q = 0; q < NSE; ++q) {
        int e = SEV[q];
        if (!EV[e].cont) continue;
        double tx = first_change(w, &EV[e].trig, w->evp[e], a, fmin(b, best));
        if (tx < best) best = tx;
    }
    return best;
}
static void record(Work *w, int gi, double t) {
    double *r = w->rec + (size_t)gi * K;
    for (int i = 0; i < N; ++i) r[i] = w->x[i];
    if (NO) { set_vol(w, t); for (int o = 0; o < NO; ++o) r[N + o] = peval(&OB[o], w->x, w->V, w->P, t, w->sl); }
    if (NR) for (int o = N; o < K; ++o)
        if (!isfinite(r[o])) die("non-finite observable during rate rule integration");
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

/* ---- MODE 3: diffusion by operator splitting (see the header) ---- */
static double binom_s(Rng *g, double n, double p, Cnt *c) {   /* study/spatial_os.c binom */
    if (n <= 0 || p <= 0) return 0;
    if (p >= 1) return n;
    c->draws++;
    if (n <= 32) { double k = 0; for (int i = 0; i < (int)n; ++i) k += unif(g) < p; return k; }
    int flip = p > 0.5; double q = flip ? 1 - p : p, mu = n * q, k;
    if (mu <= 40) {
        double r = q / (1 - q), pk = exp(n * log1p(-q)), sm = pk, u = unif(g);
        k = 0;
        while (u > sm && k < n) { pk *= r * (n - k) / (k + 1); k++; sm += pk; }
    } else {
        c->normal++;
        double z = sqrt(-2 * log(unif(g))) * cos(6.283185307179586 * unif(g));
        k = floor(mu + z * sqrt(mu * (1 - q)) + 0.5);
        if (k < 0) k = 0;
        if (k > n) k = n;
    }
    return flip ? n - k : k;
}
static void diffuse(Work *w, double t, double h, Rng *g, Cnt *c) {
    if (h <= 0) return;
    double *dx = w->d, *q = w->a;   /* d: count changes; a: per-link probabilities (hops never use a[] otherwise) */
    memset(dx, 0, sizeof(double) * N);
    set_vol(w, t);
    for (int gi = 0; gi < NHS; ++gi) {
        int s = HSRC[gi], q0 = HS_OFF[gi], q1 = HS_OFF[gi + 1];
        double n = floor(w->x[s] + 0.5);
        if (n <= 0) continue;
        double Q = 0;
        for (int u = q0; u < q1; ++u) { const Rx *r = &R[HS[u]]; double k = r->c * (r->nsc ? scale(r, w->V, w->P) : 1); q[u - q0] = -expm1(-k * h); Q += q[u - q0]; }
        if (Q > 1) { for (int u = 0; u < q1 - q0; ++u) q[u] /= Q; Q = 1; }
        double L = binom_s(g, n, Q, c), rem = Q;
        dx[s] -= L; c->hops += (long long)L;
        for (int u = q0; u < q1 && L > 0; ++u) {
            double k = u == q1 - 1 ? L : binom_s(g, L, fmin(1.0, q[u - q0] / rem), c);
            dx[R[HS[u]].ns[R[HS[u]].nd[0] > 0 ? 0 : 1]] += k;
            L -= k; rem -= q[u - q0];
        }
    }
    for (int i = 0; i < N; ++i) {
        if (dx[i] == 0) continue;
        w->x[i] += dx[i];
        if (w->x[i] < w->lo[i] || w->x[i] > w->hi[i]) exit_species(w, i, c);
    }
    c->steps++;
}

static void run_traj(double T, Rng *g, Work *w, Cnt *c) {
    for (int i = 0; i < N; ++i) w->x[i] = x0[i];
    for (int k = 0; k < NP; ++k) w->P[k] = P0[k];
    for (int k = 0; k < NC; ++k) {
        w->tb[k] = 0; w->V[k] = w->vlo[k] = w->vhi[k] = CP[k].size;
        w->tdiv[k] = CP[k].at > 0 ? tau_c(k, CP[k].at) : INFINITY;
    }
    w->tlo = w->thi = 0;
    DRNG = g;
    double t = 0, dp = T / NPART, next_part = 0, warm = T * 1e-5;   /* geometric warm-up: T*1e-5, doubling to T/NPART */
    double wend = 0;
    int full = 1, gi = 0, ti = 0;
    memset(w->fast, 0, M); memset(w->cont, 0, N);
    for (int q = 0; q < NSE; ++q) w->evp[SEV[q]] = (char)EV[SEV[q]].init;
    if (NSE) check_state(w, 0, c);
    while (gi < G && grid[gi] <= 0) record(w, gi++, 0);
    int split = MODE == 3, atb = 0;
    int level = SPLIT_LEVELS;  /* absolute startup cuts at dt/2^level, ..., dt */
    double nsplit = split ? 0 : INFINITY, hcur = 0;   /* the next step boundary; the current step's length */
    if (split) partition(w, 0, T / 100, c, 1);   /* intervals, before the first diffusion */
    for (;;) {
        if (t >= nsplit) {   /* a step boundary: the previous step's second half (then divisions, events, records) */
            if (hcur > 0) diffuse(w, t, 0.5 * hcur, g, c);
            if (NSE) check_state(w, t, c);
            atb = 1; nsplit = INFINITY;
        }
        int hard = 0;
        for (int k = 0; k < NC; ++k) if (t >= w->tdiv[k]) { divide(w, k, t, g, c); hard = 1; }
        while (ti < NTE && EV[TEV[ti]].t <= t && t < T) { fire(w, TEV[ti++], t, c); hard = 1; }
        if (hard) { if (NSE) check_state(w, t, c); full = 1; next_part = t; wend = t; }
        while (gi < G - 1 && grid[gi] <= t) record(w, gi++, t);
        double tnext = T;                                   /* the next grid time, time event or division */
        if (gi < G - 1) tnext = fmin(tnext, grid[gi]);
        if (ti < NTE) tnext = fmin(tnext, EV[TEV[ti]].t);
        for (int k = 0; k < NC; ++k) tnext = fmin(tnext, w->tdiv[k]);
        /* Like a grid boundary, a startup cut also limits the thinning window.
           Intermediate events and observations do not reset this schedule. */
        if (split && SPLIT_LEVELS && t < EPSC) {
            while (level > 0 && ldexp(EPSC, -level) <= t) --level;
            tnext = fmin(tnext, ldexp(EPSC, -level));
        }
        if (atb) {   /* the next step, cut at the next grid time, time event, division or T: its first half */
            atb = 0;
            if (t < T) {
                hcur = fmin(EPSC, tnext - t);
                nsplit = tnext - t <= EPSC ? tnext : t + hcur;
                if (!(nsplit > t)) die("MODE 3: split step too small to advance time");
                diffuse(w, t, 0.5 * hcur, g, c);
                if (NSE) check_state(w, t, c);
            }
            else hcur = 0;
        }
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
        if (nsplit < T) nb = fmin(nb, nsplit);
        double A = w->tr.t[1];
        double tc = A > 0 ? t - log(unif(g)) / A : INFINITY;
        double tstop = fmin(fmin(tc, nb), T), t0 = t;
        int ex = integrate(w, &t, tstop, g, c);
        if (NCT) {   /* a trigger reading t or a varying volume may change within the step */
            double t1 = ex >= 0 ? t : tstop, tx = crossing(w, t0, t1);
            if (tx < INFINITY) {
                t = w->nf > 0 ? t1 : tx;   /* hybrid: the fast part has moved x over the step; fire at its end */
                if (check_state(w, t, c)) { full = 1; next_part = t; wend = t; }
                continue;
            }
        }
        if (ex >= 0) continue;   /* an exit rebuilt the bounds: new candidate */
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
    if (split && hcur > 0 && nsplit <= T) diffuse(w, T, 0.5 * hcur, g, c);   /* the last step's second half */
    while (ti < NTE && EV[TEV[ti]].t <= T) fire(w, TEV[ti++], T, c);
    while (gi < G) record(w, gi++, T);
}

/* ---- MODE 2: tau-leaping on the IR model layer (see the header) ---- */
#define NCRIT 10
static void traj_init(Work *w, Rng *g) {
    for (int i = 0; i < N; ++i) w->x[i] = x0[i];
    for (int k = 0; k < NP; ++k) w->P[k] = P0[k];
    for (int k = 0; k < NC; ++k) {
        w->tb[k] = 0; w->V[k] = w->vlo[k] = w->vhi[k] = CP[k].size;
        w->tdiv[k] = CP[k].at > 0 ? tau_c(k, CP[k].at) : INFINITY;
    }
    DRNG = g;
    for (int q = 0; q < NSE; ++q) w->evp[SEV[q]] = (char)EV[SEV[q]].init;
}
static void apply(Work *w, int j, double k) {
    for (int m = 0; m < R[j].nnet; ++m) { int s = R[j].ns[m]; w->x[s] += k * R[j].nd[m]; if (w->x[s] < 0) w->x[s] = 0; }
}
/* upper bound of reaction j's propensity over [t1, t2] with the state fixed (its value if it reads neither t nor
   a varying volume) */
static double ubound(Work *w, int j, double t1, double t2) {
    Rx *r = &R[j];
    if (!r->vt) return prop(r, w->x, w, t1);
    cross_vols(w, t1, t2);
    if (r->isprog) {
        double l, h;
        ieval(&r->pr, w->x, w->x, w->cvl, w->cvh, w->P, t1, t2, w->sl, w->sh, &l, &h);
        if (!isfinite(h)) die("a propensity is unbounded over a step");
        return h > 0 ? h : 0;
    }
    double a = r->c * cnt_prod(r, w->x);
    for (int k = 0; k < r->nsc; ++k)
        a *= r->sk[k] ? pow(w->P[r->si[k]], r->se[k]) : fmax(pow(w->cvl[r->si[k]], r->se[k]), pow(w->cvh[r->si[k]], r->se[k]));
    return a;
}

static void run_traj_tau(double T, Rng *g, Work *w, Cnt *c) {
    const double EPS = EPSC;
    double *a = w->a, *mu = w->tmu, *sg = w->tsg, *xn = w->txn, *gs = w->tgs;
    char *crit = w->tcrit;
    traj_init(w, g);
    double t = 0;
    int gi = 0, ti = 0;
    if (NSE) check_state(w, 0, c);
    while (gi < G && grid[gi] <= 0) record(w, gi++, 0);
    for (;;) {
        int hard = 0;
        for (int k = 0; k < NC; ++k) if (t >= w->tdiv[k] && t < T) { divide(w, k, t, g, c); hard = 1; }
        while (ti < NTE && EV[TEV[ti]].t <= t && t < T) { fire(w, TEV[ti++], t, c); hard = 1; }
        if (hard && NSE) check_state(w, t, c);
        while (gi < G - 1 && grid[gi] <= t) record(w, gi++, t);
        if (t >= T) break;
        double tnext = T;
        if (gi < G - 1) tnext = fmin(tnext, grid[gi]);
        if (ti < NTE) tnext = fmin(tnext, EV[TEV[ti]].t);
        for (int k = 0; k < NC; ++k) tnext = fmin(tnext, w->tdiv[k]);
        double cap = tnext - t;
        if (TDEP) cap = fmin(cap, TWIN * T);
        set_vol(w, t);
        for (int k = 0; k < NC; ++k)
            if (CP[k].kind) cap = fmin(cap, CP[k].kind == 1 ? log1p(EPS) / fabs(CP[k].rate) : EPS * w->V[k] / fabs(CP[k].rate));
        if (NCT) { double tx = crossing(w, t, t + cap); if (tx < INFINITY) cap = tx - t; }
        double a0 = 0;
        for (int j = 0; j < M; ++j) { a[j] = prop(&R[j], w->x, w, t); a0 += a[j]; }
        if (a0 <= 0) { t += cap; if (NSE) check_state(w, t, c); continue; }
        double tau1 = INFINITY, lam = 0;
        if (EPS > 0) {
            for (int i = 0; i < N; ++i) { mu[i] = sg[i] = 0; gs[i] = 1; }
            for (int j = 0; j < M; ++j) {
                Rx *r = &R[j];
                crit[j] = 0;
                if (a[j] <= 0) continue;
                double L = INFINITY;
                for (int m = 0; m < r->nnet; ++m) if (r->nd[m] < 0) L = fmin(L, floor(w->x[r->ns[m]] / -r->nd[m]));
                if (L < NCRIT) { crit[j] = 1; continue; }
                for (int m = 0; m < r->nnet; ++m) { double d = r->nd[m]; mu[r->ns[m]] += d * a[j]; sg[r->ns[m]] += d * d * a[j]; }
                for (int m = 0; m < r->nre; ++m) {
                    int sp = r->rs[m];
                    double xv = w->x[sp], gv;
                    if (xv <= 0) continue;
                    if (!r->isprog) { int k = r->rn[m]; gv = r->ord * (1 + (k - 1) / fmax(xv - k + 1, 1.0)); lam = fmax(lam, a[j] * k / xv); }
                    else {   /* elasticity of the program in this species, by finite differences */
                        double h = fmax(EPS * xv, 1.0), ap, am;
                        w->x[sp] = xv + h; ap = prop(r, w->x, w, t);
                        w->x[sp] = fmax(xv - h, 0); am = prop(r, w->x, w, t);
                        w->x[sp] = xv;
                        gv = fmax(fabs(ap - a[j]), fabs(am - a[j])) / a[j] * xv / h;
                        lam = fmax(lam, a[j] / xv);
                    }
                    if (gv > gs[sp]) gs[sp] = gv;
                }
            }
            for (int i = 0; i < N; ++i) {
                if (mu[i] == 0 && sg[i] == 0) continue;
                double b = fmax(EPS * w->x[i] / gs[i], 1.0);
                if (mu[i] != 0) tau1 = fmin(tau1, b / fabs(mu[i]));
                if (sg[i] != 0) tau1 = fmin(tau1, b * b / sg[i]);
            }
            if (STAB > 0 && lam > 0 && tau1 > STAB / lam) tau1 = STAB / lam;
        }
        if (EPS <= 0 || tau1 < 10 / a0) {   /* exact steps: thinning against bounds over [t, t + cap] (exact for rates
                                               that read t or a varying volume too) */
            double tend = t + cap;
            for (int st = 0; st < (EPS <= 0 ? 1 : 100); ++st) {
                double B = 0;
                for (int q = 0; q < M; ++q) B += ubound(w, q, t, tend);
                if (B <= 0) { t = tend; break; }
                double dt = -log(unif(g)) / B;
                if (t + dt >= tend) { t = tend; break; }
                t += dt;
                set_vol(w, t);
                a0 = 0; for (int q = 0; q < M; ++q) { a[q] = prop(&R[q], w->x, w, t); a0 += a[q]; }
                double r = unif(g) * B;
                if (r >= a0) { --st; continue; }               /* thinned: no reaction (not counted as a step) */
                double acc = 0; int j = M - 1;
                for (int q = 0; q < M; ++q) { acc += a[q]; if (acc > r) { j = q; break; } }
                apply(w, j, 1); c->slow_events++;
                if (NSE && check_state(w, t, c)) break;
            }
            if (NSE) check_state(w, t, c);
            continue;
        }
        double a0c = 0;
        for (int j = 0; j < M; ++j) if (crit[j]) a0c += a[j];
        for (;;) {                                         /* leap, halving tau' until no count goes negative */
            double tau2 = a0c > 0 ? -log(unif(g)) / a0c : INFINITY, tau;
            int jc = -1;
            if (tau1 < tau2) tau = tau1;
            else {
                tau = tau2;
                double r = unif(g) * a0c, acc = 0;
                for (int j = 0; j < M; ++j) if (crit[j]) { acc += a[j]; if (acc > r) { jc = j; break; } }
            }
            if (tau >= cap) { tau = cap; jc = -1; }
            memcpy(xn, w->x, sizeof(double) * N);
            if (WIN) set_vol(w, t + 0.5 * tau);
            for (int j = 0; j < M; ++j) {
                double k = 0;
                /* a rate that reads t or a varying volume: its value at the leap's midpoint (second order in time) */
                double aj = R[j].vt && !crit[j] && a[j] > 0 ? prop(&R[j], w->x, w, t + 0.5 * tau) : a[j];
                if (!crit[j] && aj > 0) { k = pois_d(g, aj * tau); c->cand++; }
                else if (j == jc) k = 1;
                if (k) for (int q = 0; q < R[j].nnet; ++q) xn[R[j].ns[q]] += k * R[j].nd[q];
            }
            int neg = 0;
            for (int i = 0; i < N; ++i) if (xn[i] < 0) { neg = 1; break; }
            if (neg) { c->negclamp++; tau1 *= 0.5; continue; }
            memcpy(w->x, xn, sizeof(double) * N);
            t += tau; c->steps++;
            break;
        }
        if (NSE) check_state(w, t, c);
    }
    while (ti < NTE && EV[TEV[ti]].t <= T) fire(w, TEV[ti++], T, c);
    while (gi < G) record(w, gi++, T);
}

#include "hybrid_ode.h"

int main(int argc, char **argv) {
    if (argc == 2 && !strcmp(argv[1], "--rate-rules")) { puts("ssair 2"); return 0; }
    if (argc < 9) die("usage: hybrid MODEL.txt T NTRAJ SEED THETA FMIN NPART MODE [DELTA] [EPSC] [STAB] [THREADS] [SPLIT_LEVELS]");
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
    if (NR && (THETA != 0 || (MODE != 0 && MODE != 1))) die("rate rules require THETA 0 and MODE 0 or 1");
    if (NR) T = grid[G - 1];
    if (argc > 9) DELTA = atof(argv[9]);
    if (argc > 10) EPSC = atof(argv[10]);
    if (argc > 11) STAB = atof(argv[11]);
    if (MODE == 3) {
        if (!NH) die("MODE 3 needs a lattice (a hops line)");
        if (!(EPSC > 0)) die("MODE 3: EPSC is the split step dt (> 0)");
        if (argc > 13) {
            char *end;
            long levels = strtol(argv[13], &end, 10);
            if (end == argv[13] || *end || levels < 0 || levels > 20)
                die("MODE 3: SPLIT_LEVELS must be an integer from 0 to 20");
            SPLIT_LEVELS = (int)levels;
        }
        THETA = 0;
        hop_groups();
    }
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
            if (NR) run_traj_ode(T, &g, &w, &c);
            else if (MODE == 2) run_traj_tau(T, &g, &w, &c);
            else run_traj(T, &g, &w, &c);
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
            tot.hops += c.hops; tot.draws += c.draws; tot.normal += c.normal;
        }
    }
    double wall = 0;
#ifdef _OPENMP
    wall = omp_get_wtime() - w0;
#endif
    /* Continuous amounts can be many orders of magnitude apart. Use the same
       stable moments as the supervisor for the standalone ssair 2 summary. */
    Mom *last_mom = NULL;
    if (NR) {
        last_mom = mom_new(N);
        for (int b = 0; b < MB; ++b)
            mom_merge_all(last_mom, mom + (size_t)b * GK + (size_t)(G - 1) * K, N);
    }
    printf("{\"M\":%d,\"N\":%d,\"T\":%g,\"trajectories\":%d,\"theta\":%g,\"fmin\":%g,\"npart\":%d,\"mode\":\"%s\",\"delta\":%g,\"epsc\":%g,\"stab\":%g,\"wall_s\":%.3f,"
           "\"slow_events_per_traj\":%.6g,\"candidates_per_traj\":%.6g,\"steps_per_traj\":%.6g,\"fast_evals_per_traj\":%.6g,\"gauss_per_traj\":%.6g,"
           "\"exits_per_traj\":%.6g,\"avg_fast_reactions\":%.4g,\"negative_clamps\":%lld,\"partitions_per_traj\":%.4g,\"bound_rebuilds_per_traj\":%.6g,\"growth\":%g,\"divide\":%d,\"divisions_per_traj\":%.4g,\"windows_per_traj\":%.6g,"
           "\"model_events_per_traj\":%.6g,\"hops_per_traj\":%.6g,\"binomial_draws_per_traj\":%.6g,\"normal_approx_draws\":%lld,\"leaps\":%lld,\"ssa_steps\":%lld,\"retries\":%lld,\"grid\":%d,\"values\":%d,\"mean\":[",
           M, N, T, NT, THETA, FMIN, NPART, NR ? "rate_rules" : MODE == 3 ? "split" : MODE == 2 ? "tau" : MODE ? "cle" : "ode", DELTA, EPSC, STAB, wall, (double)tot.slow_events / NT, (double)tot.cand / NT,
           (double)tot.steps / NT, (double)tot.fast_evals / NT, (double)tot.gauss / NT, (double)tot.exits / NT,
           tot.parts ? (double)tot.nfast_sum / tot.parts : 0, tot.negclamp, (double)tot.parts / NT, (double)tot.rebuilds / NT,
           GROW, DIVIDE, (double)tot.divisions / NT, (double)tot.windows / NT, (double)tot.events / NT,
           (double)tot.hops / NT, (double)tot.draws / NT, tot.normal,
           MODE == 2 ? tot.steps : 0LL, MODE == 2 ? tot.slow_events : 0LL, MODE == 2 ? tot.negclamp : 0LL, G, K);
    for (int i = 0; i < N; ++i)
        printf(NR ? "%s%.17g" : "%s%.8g", i ? "," : "", NR ? last_mom[i].mean : sum[i] / NT);
    printf("],\"var\":[");
    for (int i = 0; i < N; ++i) {
        double m = sum[i] / NT;
        printf(NR ? "%s%.17g" : "%s%.8g", i ? "," : "", NR ? last_mom[i].M2 / NT : sq[i] / NT - m * m);
    }
    free(last_mom);
    printf("]");
    if (MODE == 3) printf(",\"split_levels\":%d", SPLIT_LEVELS);
    printf(",\"slow_events\":%lld", tot.slow_events);
    if (NR) printf(",\"ode_rtol\":%.17g,\"ode_atol\":%.17g,\"ode_events\":%lld", ODE_RTOL, ODE_ATOL, tot.slow_events);
    if (mom_wanted()) mom_print_b(stdout, mom, GK, MB);
    printf("}\n");
    return 0;
}
