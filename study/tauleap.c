/* tauleap: adaptive explicit tau-leaping (Cao, Gillespie, Petzold, J. Chem. Phys. 124:044109, 2006),
 * for the approximation study (study/README.md). Double precision, OpenMP over trajectories.
 *
 * Per step: critical reactions (fewer than NC firings left before a reactant runs out) are excluded
 * from the Poisson leap and fire at most once, at an exponential time; tau' bounds the relative change
 * of every species by EPS (g_i of the highest-order reaction); if tau' < 10 / a0 the step is replaced by
 * up to 100 exact SSA steps; a leap that would make a count negative is retried with tau' halved.
 *
 * Usage: tauleap MODEL.txt T NTRAJ SEED EPS [THREADS] [STAB] > out.json   (MODEL.txt as for netstat)
 * STAB > 0 caps tau at STAB / lambda, lambda = the largest per-molecule consumption rate of any
 * reactant of a non-critical reaction (a stiffness guard; explicit leaping is unstable for tau*lambda > 2).
 * EPS = 0 runs the exact direct method (the same code path's SSA steps only), as a reference.
 * Output: per-species mean and variance at T (N <= 400), steps by kind, firings, and the work a leap
 * engine would do (Poisson draws).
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

typedef struct { int nre, rs[2], rn[2], nnet, *ns, *nd; double c; } Rx;
static int M, N, *x0, *hor;
static Rx *R;
static double EPS, STAB;
#define NC 10

static void die(const char *m) { fprintf(stderr, "tauleap: %s\n", m); exit(2); }

static void load(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) die("cannot open model");
    if (fscanf(f, "%d %d", &M, &N) != 2) die("bad header");
    x0 = malloc(sizeof(int) * N);
    for (int i = 0; i < N; ++i) if (fscanf(f, "%d", &x0[i]) != 1) die("bad x0");
    R = calloc(M, sizeof(Rx));
    hor = calloc(N, sizeof(int));
    for (int j = 0; j < M; ++j) {
        Rx *r = &R[j];
        if (fscanf(f, "%lf %d", &r->c, &r->nre) != 2 || r->nre > 2) die("bad reaction");
        int ord = 0;
        for (int k = 0; k < r->nre; ++k) { if (fscanf(f, "%d %d", &r->rs[k], &r->rn[k]) != 2) die("bad reactant"); if (r->rn[k] > 2) die("stoichiometry > 2: C(x, k) is computed for k <= 2 only"); ord += r->rn[k]; }
        for (int k = 0; k < r->nre; ++k) { int o = r->rn[k] == 2 ? 3 : ord; if (o > hor[r->rs[k]]) hor[r->rs[k]] = o; }
        if (fscanf(f, "%d", &r->nnet) != 1) die("bad net");
        r->ns = malloc(sizeof(int) * (r->nnet + 1)); r->nd = malloc(sizeof(int) * (r->nnet + 1));
        for (int k = 0; k < r->nnet; ++k) if (fscanf(f, "%d %d", &r->ns[k], &r->nd[k]) != 2) die("bad change");
    }
    fclose(f);
}

static inline double prop(const Rx *r, const int64_t *x) {
    double a = r->c;
    for (int k = 0; k < r->nre; ++k) { double v = (double)x[r->rs[k]]; a *= (r->rn[k] == 2) ? v * (v - 1) * 0.5 : v; }
    return a > 0 ? a : 0;
}

typedef struct { uint64_t s[4]; } Rng;
static inline uint64_t rotl(uint64_t v, int k) { return (v << k) | (v >> (64 - k)); }
static inline uint64_t nxt(Rng *g) {
    uint64_t *s = g->s, r = rotl(s[1] * 5, 7) * 9, t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45);
    return r;
}
static inline double unif(Rng *g) { return ((nxt(g) >> 11) + 0.5) * 0x1.0p-53; }
static void seed_rng(Rng *g, uint64_t seed) {
    for (int i = 0; i < 4; ++i) {
        seed += 0x9E3779B97F4A7C15ull;
        uint64_t z = seed;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
        g->s[i] = z ^ (z >> 31);
    }
}

/* Poisson: inversion below mean 30, PTRS (Hoermann 1993) above. */
static int64_t poisson(Rng *g, double mu) {
    if (mu <= 0) return 0;
    if (mu < 30) {
        double p = exp(-mu), s = p, u = unif(g); int64_t k = 0;
        while (u > s && k < 1000) { k++; p *= mu / k; s += p; }
        return k;
    }
    double slam = sqrt(mu), loglam = log(mu), b = 0.931 + 2.53 * slam, a = -0.059 + 0.02483 * b;
    double invalpha = 1.1239 + 1.1328 / (b - 3.4), vr = 0.9277 - 3.6224 / (b - 2);
    for (;;) {
        double U = unif(g) - 0.5, V = unif(g), us = 0.5 - fabs(U);
        int64_t k = (int64_t)floor((2 * a / us + b) * U + mu + 0.43);
        if (us >= 0.07 && V <= vr) return k;
        if (k < 0 || (us < 0.013 && V > us)) continue;
        if (log(V) + log(invalpha) - log(a / (us * us) + b) <= -mu + k * loglam - lgamma((double)k + 1)) return k;
    }
}

typedef struct { long long leaps, ssa, retries, firings, draws, pfire, capped; } Cnt;

static void ssa_step(int64_t *x, double *a, double a0, Rng *g, Cnt *c) {
    double r = unif(g) * a0, acc = 0; int j = M - 1;
    for (int q = 0; q < M; ++q) { acc += a[q]; if (acc > r) { j = q; break; } }
    for (int k = 0; k < R[j].nnet; ++k) x[R[j].ns[k]] += R[j].nd[k];
    c->ssa++; c->firings++;
}

static void run_traj(double T, Rng *g, int64_t *x, double *a, char *crit, double *mu, double *sg, int64_t *xn, int64_t *kf, Cnt *c) {
    for (int i = 0; i < N; ++i) x[i] = x0[i];
    double t = 0;
    for (;;) {
        double a0 = 0;
        for (int j = 0; j < M; ++j) { a[j] = prop(&R[j], x); a0 += a[j]; }
        if (a0 <= 0) return;
        double tau1 = INFINITY, lam = 0;
        if (EPS > 0) {
            for (int i = 0; i < N; ++i) mu[i] = sg[i] = 0;
            for (int j = 0; j < M; ++j) {
                crit[j] = 0;
                if (a[j] <= 0) continue;
                int64_t L = INT64_MAX;
                for (int k = 0; k < R[j].nnet; ++k) if (R[j].nd[k] < 0) { int64_t l = x[R[j].ns[k]] / -R[j].nd[k]; if (l < L) L = l; }
                if (L < NC) { crit[j] = 1; continue; }
                for (int k = 0; k < R[j].nnet; ++k) { double d = R[j].nd[k]; mu[R[j].ns[k]] += d * a[j]; sg[R[j].ns[k]] += d * d * a[j]; }
                for (int k = 0; k < R[j].nre; ++k) { int s = R[j].rs[k]; double r = a[j] * R[j].rn[k] / (double)x[s]; if (r > lam) lam = r; }
            }
            for (int i = 0; i < N; ++i) {
                if (mu[i] == 0 && sg[i] == 0) continue;
                double xi = (double)x[i], gg = 1;
                if (hor[i] == 2) gg = 2; else if (hor[i] == 3) gg = xi > 1 ? 2 + 1 / (xi - 1) : 3;
                double b = fmax(EPS * xi / gg, 1.0);
                if (mu[i] != 0) tau1 = fmin(tau1, b / fabs(mu[i]));
                if (sg[i] != 0) tau1 = fmin(tau1, b * b / sg[i]);
            }
            if (STAB > 0 && lam > 0 && tau1 > STAB / lam) { tau1 = STAB / lam; c->capped++; }
        }
        if (EPS <= 0 || tau1 < 10 / a0) {               /* exact steps */
            for (int s = 0; s < (EPS <= 0 ? 1 : 100); ++s) {
                double dt = -log(unif(g)) / a0;
                if (t + dt >= T) return;
                t += dt;
                ssa_step(x, a, a0, g, c);
                if (s + 1 < 100 && EPS > 0) { a0 = 0; for (int j = 0; j < M; ++j) { a[j] = prop(&R[j], x); a0 += a[j]; } if (a0 <= 0) return; }
            }
            continue;
        }
        double a0c = 0;
        for (int j = 0; j < M; ++j) if (crit[j]) a0c += a[j];
        for (;;) {                                        /* leap, halving tau' until no count goes negative */
            double tau2 = a0c > 0 ? -log(unif(g)) / a0c : INFINITY, tau;
            int jc = -1;
            if (tau1 < tau2) tau = tau1;
            else {
                tau = tau2;
                double r = unif(g) * a0c, acc = 0;
                for (int j = 0; j < M; ++j) if (crit[j]) { acc += a[j]; if (acc > r) { jc = j; break; } }
            }
            int last = 0;
            if (t + tau >= T) { tau = T - t; jc = -1; last = 1; }
            memcpy(xn, x, sizeof(int64_t) * N);
            long long fired = 0;
            for (int j = 0; j < M; ++j) {
                int64_t k = 0;
                if (!crit[j] && a[j] > 0) { k = poisson(g, a[j] * tau); c->draws++; c->pfire += k; }
                else if (j == jc) k = 1;
                kf[j] = k; fired += k;
                if (k) for (int q = 0; q < R[j].nnet; ++q) xn[R[j].ns[q]] += k * R[j].nd[q];
            }
            int neg = 0;
            for (int i = 0; i < N; ++i) if (xn[i] < 0) { neg = 1; break; }
            if (neg) { c->retries++; tau1 *= 0.5; continue; }
            memcpy(x, xn, sizeof(int64_t) * N);
            t += tau; c->leaps++; c->firings += fired;
            if (last) return;
            break;
        }
    }
}

int main(int argc, char **argv) {
    if (argc < 6) die("usage: tauleap MODEL.txt T NTRAJ SEED EPS [THREADS]");
    load(argv[1]);
    double T = atof(argv[2]); int K = atoi(argv[3]); uint64_t seed = strtoull(argv[4], NULL, 10);
    EPS = atof(argv[5]); STAB = argc > 7 ? atof(argv[7]) : 0;
#ifdef _OPENMP
    if (argc > 6) omp_set_num_threads(atoi(argv[6]));
    double w0 = omp_get_wtime();
#endif
    double *sum = calloc(N, sizeof(double)), *sq = calloc(N, sizeof(double));
    int MB = mom_batches();
    Mom *mom = mom_new(MB * N);
    Cnt tot = {0};
    #pragma omp parallel
    {
        int64_t *x = malloc(sizeof(int64_t) * N), *xn = malloc(sizeof(int64_t) * N), *kf = malloc(sizeof(int64_t) * M);
        double *a = malloc(sizeof(double) * M), *mu = malloc(sizeof(double) * N), *sg = malloc(sizeof(double) * N);
        char *crit = calloc(M, 1);
        double *ls = calloc(N, sizeof(double)), *lq = calloc(N, sizeof(double));
        Mom *lm = mom_new(MB * N);
        Cnt c = {0};
        #pragma omp for schedule(dynamic, 16)
        for (int k = 0; k < K; ++k) {
            Rng g; seed_rng(&g, seed * 1000003ull + (uint64_t)k);
            run_traj(T, &g, x, a, crit, mu, sg, xn, kf, &c);
            for (int i = 0; i < N; ++i) { ls[i] += (double)x[i]; lq[i] += (double)x[i] * (double)x[i]; mom_add(&lm[(size_t)(k % MB) * N + i], (double)x[i]); }
        }
        #pragma omp critical
        {
            for (int i = 0; i < N; ++i) { sum[i] += ls[i]; sq[i] += lq[i]; }
            mom_merge_all(mom, lm, MB * N);
            tot.leaps += c.leaps; tot.ssa += c.ssa; tot.retries += c.retries; tot.firings += c.firings; tot.draws += c.draws; tot.pfire += c.pfire; tot.capped += c.capped;
        }
        free(x); free(xn); free(kf); free(a); free(mu); free(sg); free(crit); free(ls); free(lq); free(lm);
    }
    double wall = 0;
#ifdef _OPENMP
    wall = omp_get_wtime() - w0;
#endif
    long long steps = tot.leaps + tot.ssa;
    printf("{\"M\":%d,\"N\":%d,\"T\":%g,\"trajectories\":%d,\"eps\":%g,\"wall_s\":%.3f,\"leaps\":%lld,\"ssa_steps\":%lld,\"retries\":%lld,"
           "\"firings\":%lld,\"poisson_draws\":%lld,\"steps_per_traj\":%.6g,\"firings_per_step\":%.6g,\"leap_fraction_of_firings\":%.6g,\"stab\":%g,\"capped_steps\":%lld",
           M, N, T, K, EPS, wall, tot.leaps, tot.ssa, tot.retries, tot.firings, tot.draws, (double)steps / K,
           steps ? (double)tot.firings / steps : 0, tot.firings ? (double)tot.pfire / tot.firings : 0, STAB, tot.capped);
    if (N <= 400) {
        printf(",\"mean\":[");
        for (int i = 0; i < N; ++i) printf("%s%.8g", i ? "," : "", sum[i] / K);
        printf("],\"var\":[");
        for (int i = 0; i < N; ++i) { double m = sum[i] / K; printf("%s%.8g", i ? "," : "", sq[i] / K - m * m); }
        printf("]");
    }
    if (mom_wanted()) mom_print_b(stdout, mom, N, MB);
    printf("}\n");
    return 0;
}
