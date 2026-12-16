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

typedef struct { int nre, rs[2], rn[2], nnet, *ns, *nd, ord; double c; } Rx;
static int M, N, *x0, *dep_off, *dep;
static Rx *R;
static double THETA, FMIN, DELTA = 0.1, EPSC = 0.005, STAB = 0.01;
static int NPART, MODE, TRACE;
static double GROW = 0, DV = 0.01;   /* volume growth rate (1/time) and the relative volume change per bound window */
static int DIVIDE = 0;

static void die(const char *m) { fprintf(stderr, "hybrid: %s\n", m); exit(2); }

static void load(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) die("cannot open model");
    if (fscanf(f, "%d %d", &M, &N) != 2) die("bad header");
    x0 = malloc(sizeof(int) * N);
    for (int i = 0; i < N; ++i) if (fscanf(f, "%d", &x0[i]) != 1) die("bad x0");
    R = calloc(M, sizeof(Rx));
    for (int j = 0; j < M; ++j) {
        Rx *r = &R[j];
        if (fscanf(f, "%lf %d", &r->c, &r->nre) != 2 || r->nre > 2) die("bad reaction");
        for (int k = 0; k < r->nre; ++k) { if (fscanf(f, "%d %d", &r->rs[k], &r->rn[k]) != 2) die("bad reactant"); r->ord += r->rn[k]; }
        if (fscanf(f, "%d", &r->nnet) != 1) die("bad net");
        r->ns = malloc(sizeof(int) * (r->nnet + 1)); r->nd = malloc(sizeof(int) * (r->nnet + 1));
        for (int k = 0; k < r->nnet; ++k) if (fscanf(f, "%d %d", &r->ns[k], &r->nd[k]) != 2) die("bad change");
    }
    fclose(f);
    int *cnt = calloc(N + 1, sizeof(int)), *fill = calloc(N, sizeof(int));
    for (int j = 0; j < M; ++j) for (int k = 0; k < R[j].nre; ++k) cnt[R[j].rs[k] + 1]++;
    dep_off = calloc(N + 1, sizeof(int));
    for (int i = 0; i < N; ++i) dep_off[i + 1] = dep_off[i] + cnt[i + 1];
    dep = malloc(sizeof(int) * (dep_off[N] + 1));
    for (int j = 0; j < M; ++j) for (int k = 0; k < R[j].nre; ++k) { int s = R[j].rs[k]; dep[dep_off[s] + fill[s]++] = j; }
    free(cnt); free(fill);
}

static inline double prop(const Rx *r, const double *x) {
    double a = r->c;
    for (int k = 0; k < r->nre; ++k) { double v = x[r->rs[k]]; a *= (r->rn[k] == 2) ? v * (v - 1) * 0.5 : v; }
    return a > 0 ? a : 0;
}

/* Volume factor of a reaction of molecular order ord: zero-order c*V, first-order c, bimolecular c/V. */
static inline double vfac(int ord, double V) { return ord == 1 ? 1 : ord == 0 ? V : ord == 2 ? 1 / V : pow(V, 1 - ord); }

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

typedef struct { long long slow_events, cand, steps, fast_evals, gauss, exits, parts, nfast_sum, negclamp, rebuilds, divisions, windows; } Cnt;

typedef struct {   /* per-thread work arrays */
    double *x, *lo, *hi, *xlo, *xhi, *alo, *d, *a;
    char *fast, *cont, *nfast, *ncont, *rb;
    int *flist, nf, *clist, nc;
    double tb, vlo, vhi;   /* cell-cycle start time; volume range over the current bound window */
    Tree tr;
} Work;

static void work_init(Work *w) {
    w->x = malloc(sizeof(double) * N); w->lo = malloc(sizeof(double) * N); w->hi = malloc(sizeof(double) * N);
    w->xlo = malloc(sizeof(double) * N); w->xhi = malloc(sizeof(double) * N); w->d = malloc(sizeof(double) * N);
    w->alo = malloc(sizeof(double) * M); w->a = malloc(sizeof(double) * M);
    w->fast = calloc(M, 1); w->cont = calloc(N, 1); w->flist = malloc(sizeof(int) * M);
    w->nfast = calloc(M, 1); w->ncont = calloc(N, 1); w->rb = calloc(M, 1); w->clist = malloc(sizeof(int) * N); w->nc = 0;
    w->tb = 0; w->vlo = w->vhi = 1;
    tree_init(&w->tr, M);
}

static inline double vol(const Work *w, double t) { return GROW > 0 ? exp(GROW * (t - w->tb)) : 1; }

static void interval(Work *w, int s) {
    double v = w->x[s], d = DELTA * v;
    if (w->cont[s]) { w->lo[s] = v - d; w->hi[s] = v + d; }
    else { w->lo[s] = v - floor(d); w->hi[s] = v + ceil(d); }   /* integer counts; width 0 at 0 */
    if (w->lo[s] < 0) w->lo[s] = 0;
}

static void bound(Work *w, int j) {
    if (w->fast[j]) { w->alo[j] = 0; tree_set(&w->tr, j, 0); return; }
    for (int m = 0; m < R[j].nre; ++m) { int s = R[j].rs[m]; w->xlo[s] = w->lo[s]; w->xhi[s] = w->hi[s]; }
    double f1 = vfac(R[j].ord, w->vlo), f2 = vfac(R[j].ord, w->vhi);
    w->alo[j] = prop(&R[j], w->xlo) * fmin(f1, f2);
    tree_set(&w->tr, j, prop(&R[j], w->xhi) * fmax(f1, f2));
}

static void exit_species(Work *w, int s, Cnt *c) {
    c->exits++;
    interval(w, s);
    for (int q = dep_off[s]; q < dep_off[s + 1]; ++q) bound(w, dep[q]);
}

/* Re-decide the fast set. Incremental: only species whose role changed (or that were rounded back to integers)
   get new intervals, and only reactions whose fast flag changed or that read such a species get new bounds. */
static void partition(Work *w, double tw, Cnt *c, int full) {
    c->parts++;
    char *nfast = w->nfast, *ncont = w->ncont, *rb = w->rb;
    memset(ncont, 0, N);
    int nf = 0;
    for (int j = 0; j < M; ++j) {
        int f = THETA > 0;
        for (int m = 0; f && m < R[j].nre; ++m) if (w->x[R[j].rs[m]] < THETA) f = 0;
        for (int m = 0; f && m < R[j].nnet; ++m) if (w->x[R[j].ns[m]] < THETA) f = 0;
        if (f && prop(&R[j], w->x) * vfac(R[j].ord, w->vlo) * tw < FMIN) f = 0;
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
        double lam = 0, V = vol(w, *t);
        for (int q = 0; q < w->nc; ++q) w->d[w->clist[q]] = 0;
        for (int q = 0; q < w->nf; ++q) {
            int j = w->flist[q];
            double a = prop(&R[j], w->x) * vfac(R[j].ord, V);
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

/* Division: every count goes to Binomial(n, 1/2) (popcounts of random bits: exact); we follow one daughter. */
static void divide(Work *w, Rng *g, Cnt *c) {
    c->divisions++;
    for (int i = 0; i < N; ++i) {
        long long n = (long long)floor(w->x[i] + 0.5), k = 0;
        for (; n >= 64; n -= 64) k += __builtin_popcountll(nxt(g));
        if (n > 0) k += __builtin_popcountll(nxt(g) & ((1ull << n) - 1));
        w->x[i] = (double)k;
    }
}

static void run_traj(double T, Rng *g, Work *w, Cnt *c) {
    for (int i = 0; i < N; ++i) w->x[i] = x0[i];
    double t = 0, dp = T / NPART, next_part = 0, warm = T * 1e-5;   /* geometric warm-up: T*1e-5, doubling to T/NPART */
    double tcyc = GROW > 0 ? log(2) / GROW : INFINITY, tdiv = DIVIDE ? tcyc : INFINITY;
    double WG = GROW > 0 ? log1p(DV) / GROW : INFINITY, wend = 0;
    int full = 1;
    memset(w->fast, 0, M); memset(w->cont, 0, N);
    w->tb = 0; w->vlo = w->vhi = 1;
    for (;;) {
        if (t >= tdiv) { divide(w, g, c); w->tb = tdiv; tdiv += tcyc; full = 1; next_part = t; wend = t; }
        int refresh = 0;
        if (GROW > 0 && t >= wend) {   /* new bound window: volume range [V(t), V(wend)] */
            wend = fmin(t + WG, tdiv);
            w->vlo = vol(w, t); w->vhi = vol(w, wend);
            refresh = 1; c->windows++;
        }
        if (t >= next_part) {
            partition(w, T / 100, c, full); full = 0;
            if (warm < dp) { next_part += warm; warm *= 2; } else next_part += dp;
        }
        if (refresh)   /* volume-dependent bounds (order != 1) */
            for (int j = 0; j < M; ++j) if (R[j].ord != 1 && !w->fast[j]) { bound(w, j); c->rebuilds++; }
        double nb = fmin(next_part, fmin(GROW > 0 ? wend : INFINITY, tdiv));
        double A = w->tr.t[1];
        double tc = A > 0 ? t - log(unif(g)) / A : INFINITY;
        double tstop = fmin(fmin(tc, nb), T);
        if (integrate(w, &t, tstop, g, c) >= 0) continue;   /* an exit rebuilt the bounds: new candidate */
        t = tstop;
        if (tstop >= T && tc >= T) break;
        if (tc > nb) continue;                                /* window, repartition or division first */
        c->cand++;
        int j = tree_pick(&w->tr, unif(g) * A);
        double ahi = w->tr.t[w->tr.P + j], u = unif(g) * ahi;
        if (u > w->alo[j] && u > prop(&R[j], w->x) * vfac(R[j].ord, vol(w, t))) continue;
        c->slow_events++;
        for (int m = 0; m < R[j].nnet; ++m) {
            int s = R[j].ns[m];
            w->x[s] += R[j].nd[m];
            if (w->x[s] < 0) { w->x[s] = 0; c->negclamp++; }
            if (w->x[s] < w->lo[s] || w->x[s] > w->hi[s]) exit_species(w, s, c);
        }
    }
}

int main(int argc, char **argv) {
    if (argc < 9) die("usage: hybrid MODEL.txt T NTRAJ SEED THETA FMIN NPART MODE [DELTA] [EPSC] [STAB] [THREADS]");
    load(argv[1]);
    TRACE = getenv("HYBRID_TRACE") != NULL;
    if (getenv("HYBRID_GROWTH")) GROW = atof(getenv("HYBRID_GROWTH"));
    if (getenv("HYBRID_DIVIDE")) DIVIDE = atoi(getenv("HYBRID_DIVIDE"));
    if (getenv("HYBRID_DV")) DV = atof(getenv("HYBRID_DV"));
    double T = atof(argv[2]); int K = atoi(argv[3]); uint64_t seed = strtoull(argv[4], NULL, 10);
    THETA = atof(argv[5]); FMIN = atof(argv[6]); NPART = atoi(argv[7]); MODE = atoi(argv[8]);
    if (argc > 9) DELTA = atof(argv[9]);
    if (argc > 10) EPSC = atof(argv[10]);
    if (argc > 11) STAB = atof(argv[11]);
#ifdef _OPENMP
    if (argc > 12) omp_set_num_threads(atoi(argv[12]));
    double w0 = omp_get_wtime();
#endif
    double *sum = calloc(N, sizeof(double)), *sq = calloc(N, sizeof(double));
    int MB = mom_batches();
    Mom *mom = mom_new(MB * N);
    Cnt tot = {0};
    #pragma omp parallel
    {
        Work w; work_init(&w);
        double *ls = calloc(N, sizeof(double)), *lq = calloc(N, sizeof(double));
        Mom *lm = mom_new(MB * N);
        Cnt c = {0};
        #pragma omp for schedule(dynamic, 1)
        for (int k = 0; k < K; ++k) {
            Rng g; seed_rng(&g, seed * 1000003ull + (uint64_t)k);
            run_traj(T, &g, &w, &c);
            for (int i = 0; i < N; ++i) { ls[i] += w.x[i]; lq[i] += w.x[i] * w.x[i]; mom_add(&lm[(size_t)(k % MB) * N + i], w.x[i]); }
        }
        #pragma omp critical
        {
            for (int i = 0; i < N; ++i) { sum[i] += ls[i]; sq[i] += lq[i]; }
            mom_merge_all(mom, lm, MB * N);
            tot.slow_events += c.slow_events; tot.cand += c.cand; tot.steps += c.steps; tot.fast_evals += c.fast_evals;
            tot.gauss += c.gauss; tot.exits += c.exits; tot.parts += c.parts; tot.nfast_sum += c.nfast_sum; tot.negclamp += c.negclamp;
            tot.rebuilds += c.rebuilds; tot.divisions += c.divisions; tot.windows += c.windows;
        }
    }
    double wall = 0;
#ifdef _OPENMP
    wall = omp_get_wtime() - w0;
#endif
    printf("{\"M\":%d,\"N\":%d,\"T\":%g,\"trajectories\":%d,\"theta\":%g,\"fmin\":%g,\"npart\":%d,\"mode\":\"%s\",\"delta\":%g,\"epsc\":%g,\"stab\":%g,\"wall_s\":%.3f,"
           "\"slow_events_per_traj\":%.6g,\"candidates_per_traj\":%.6g,\"steps_per_traj\":%.6g,\"fast_evals_per_traj\":%.6g,\"gauss_per_traj\":%.6g,"
           "\"exits_per_traj\":%.6g,\"avg_fast_reactions\":%.4g,\"negative_clamps\":%lld,\"partitions_per_traj\":%.4g,\"bound_rebuilds_per_traj\":%.6g,\"growth\":%g,\"divide\":%d,\"divisions_per_traj\":%.4g,\"windows_per_traj\":%.6g,\"mean\":[",
           M, N, T, K, THETA, FMIN, NPART, MODE ? "cle" : "ode", DELTA, EPSC, STAB, wall, (double)tot.slow_events / K, (double)tot.cand / K,
           (double)tot.steps / K, (double)tot.fast_evals / K, (double)tot.gauss / K, (double)tot.exits / K,
           tot.parts ? (double)tot.nfast_sum / tot.parts : 0, tot.negclamp, (double)tot.parts / K, (double)tot.rebuilds / K,
           GROW, DIVIDE, (double)tot.divisions / K, (double)tot.windows / K);
    for (int i = 0; i < N; ++i) printf("%s%.8g", i ? "," : "", sum[i] / K);
    printf("],\"var\":[");
    for (int i = 0; i < N; ++i) { double m = sum[i] / K; printf("%s%.8g", i ? "," : "", sq[i] / K - m * m); }
    printf("]");
    if (mom_wanted()) mom_print_b(stdout, mom, N, MB);
    printf("}\n");
    return 0;
}
