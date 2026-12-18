/* spatial_os: operator-splitting simulation of the reaction-diffusion master equation on a voxel grid, in the
 * manner of multiparticle diffusion (MPD-RDME, Lattice Microbes) and STEPS' TetOpSplit. For the study
 * (study/spatial.md). Double precision rates, integer counts, OpenMP over trajectories.
 *
 * Each step of length DT (Strang splitting): diffusion for DT/2, reactions for DT, diffusion for DT/2.
 *   Reactions: in every voxel independently, the exact direct method of the base network over the step.
 *     These are V independent well-mixed SSA problems of one small network: what a Design A lane does for
 *     its trajectory slots.
 *   Diffusion: for each voxel and species, the molecules that leave in time h are Binomial(n, m q) with the
 *     per-link probability q = 1 - exp(-k h) (m neighbours, hop rate k to each); they are split evenly at random
 *     among the neighbours (sequential binomials). At most one hop per molecule per half step: the method's
 *     approximation, O(k h). The per-link q keeps detailed balance on every link, so a uniform state is
 *     stationary for any h.
 *
 * Input file (made by study/spatial_os.py):
 *   M N V D             reactions, species, voxels, dims
 *   n_1 .. n_D          grid shape (row-major voxel index)
 *   V lines of N initial counts
 *   M lines: c nreac (s n)* nnet (s d)* nwhere v*   (nwhere = 0: every voxel; c already volume-scaled)
 *   N hop rates
 * Usage: spatial_os INPUT T NTRAJ SEED DT [THREADS] > out.json
 * Output: per-voxel-species mean and variance at T (index v * N + i), reaction events, hops, binomial draws.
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

typedef struct { int nre, rs[2], rn[2], nnet, ns[4], nd[4]; double c; char *in; } Rx;
static int M, N, V, D, shape[3], *x0, *nbr, *nnb;
static double *hop;
static Rx *R;

static void die(const char *m) { fprintf(stderr, "spatial_os: %s\n", m); exit(2); }

static void load(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) die("cannot open input");
    if (fscanf(f, "%d %d %d %d", &M, &N, &V, &D) != 4 || D < 1 || D > 3) die("bad header");
    for (int d = 0; d < D; ++d) if (fscanf(f, "%d", &shape[d]) != 1) die("bad shape");
    x0 = malloc(sizeof(int) * V * N);
    for (int q = 0; q < V * N; ++q) if (fscanf(f, "%d", &x0[q]) != 1) die("bad x0");
    R = calloc(M, sizeof(Rx));
    for (int j = 0; j < M; ++j) {
        Rx *r = &R[j]; int nw;
        if (fscanf(f, "%lf %d", &r->c, &r->nre) != 2 || r->nre > 2) die("bad reaction");
        for (int k = 0; k < r->nre; ++k) if (fscanf(f, "%d %d", &r->rs[k], &r->rn[k]) != 2) { die("bad reactant"); } else if (r->rn[k] > 2) die("stoichiometry > 2: C(x, k) is computed for k <= 2 only");
        if (fscanf(f, "%d", &r->nnet) != 1 || r->nnet > 4) die("bad net");
        for (int k = 0; k < r->nnet; ++k) if (fscanf(f, "%d %d", &r->ns[k], &r->nd[k]) != 2) die("bad change");
        if (fscanf(f, "%d", &nw) != 1) die("bad where");
        r->in = malloc(V);
        memset(r->in, nw == 0, V);
        for (int k = 0; k < nw; ++k) { int v; if (fscanf(f, "%d", &v) != 1) die("bad voxel"); r->in[v] = 1; }
    }
    hop = malloc(sizeof(double) * N);
    for (int i = 0; i < N; ++i) if (fscanf(f, "%lf", &hop[i]) != 1) die("bad hop");
    fclose(f);
    nbr = malloc(sizeof(int) * V * 6); nnb = calloc(V, sizeof(int));
    int n0 = shape[0], n1 = D > 1 ? shape[1] : 1, n2 = D > 2 ? shape[2] : 1;
    for (int a = 0; a < n0; ++a) for (int b = 0; b < n1; ++b) for (int c = 0; c < n2; ++c) {
        int v = (a * n1 + b) * n2 + c;
        int cand[6][3] = {{a - 1, b, c}, {a + 1, b, c}, {a, b - 1, c}, {a, b + 1, c}, {a, b, c - 1}, {a, b, c + 1}};
        for (int q = 0; q < 2 * D; ++q) {
            int A = cand[q][0], B = cand[q][1], C = cand[q][2];
            if (A < 0 || A >= n0 || B < 0 || B >= n1 || C < 0 || C >= n2) continue;
            nbr[v * 6 + nnb[v]++] = (A * n1 + B) * n2 + C;
        }
    }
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

/* Binomial(n, p): exact. Bernoulli sum for n <= 32, else inversion on the smaller tail (mean <= 40), else
   a normal approximation with continuity correction (large counts only; flagged in the output). */
static long long NORMAL_APPROX;
static int64_t binom(Rng *g, int64_t n, double p) {
    if (n <= 0 || p <= 0) return 0;
    if (p >= 1) return n;
    if (n <= 32) { int64_t k = 0; for (int64_t i = 0; i < n; ++i) k += unif(g) < p; return k; }
    int flip = p > 0.5; double q = flip ? 1 - p : p;
    double mu = n * q;
    int64_t k;
    if (mu <= 40) {
        double r = q / (1 - q), pk = exp(n * log1p(-q)), s = pk, u = unif(g);
        k = 0;
        while (u > s && k < n) { pk *= r * (double)(n - k) / (double)(k + 1); k++; s += pk; }
    } else {
        #pragma omp atomic
        NORMAL_APPROX++;
        double u1 = unif(g), u2 = unif(g), z = sqrt(-2 * log(u1)) * cos(6.283185307179586 * u2);
        k = (int64_t)floor(mu + z * sqrt(mu * (1 - q)) + 0.5);
        if (k < 0) k = 0;
        if (k > n) k = n;
    }
    return flip ? n - k : k;
}

typedef struct { long long rx_events, hops, draws; } Cnt;

static inline double prop(const Rx *r, const int64_t *x) {
    double a = r->c;
    for (int k = 0; k < r->nre; ++k) { double v = (double)x[r->rs[k]]; a *= (r->rn[k] == 2) ? v * (v - 1) * 0.5 : v; }
    return a > 0 ? a : 0;
}

static void react(int64_t *x, int v, double h, Rng *g, double *a, Cnt *c) {
    int64_t *xv = x + (size_t)v * N;
    double t = 0;
    for (;;) {
        double a0 = 0;
        for (int j = 0; j < M; ++j) { a[j] = R[j].in[v] ? prop(&R[j], xv) : 0; a0 += a[j]; }
        if (a0 <= 0) return;
        t += -log(unif(g)) / a0;
        if (t >= h) return;
        double r = unif(g) * a0, s = 0; int j = M - 1;
        for (int q = 0; q < M; ++q) { s += a[q]; if (s > r) { j = q; break; } }
        for (int k = 0; k < R[j].nnet; ++k) xv[R[j].ns[k]] += R[j].nd[k];
        c->rx_events++;
    }
}

static void diffuse(int64_t *x, int64_t *mv, double h, Rng *g, Cnt *c) {
    memset(mv, 0, sizeof(int64_t) * V * N);
    for (int v = 0; v < V; ++v) {
        int m = nnb[v];
        for (int i = 0; i < N; ++i) {
            int64_t n = x[(size_t)v * N + i];
            if (!n || hop[i] <= 0 || !m) continue;
            /* per-link probability q = 1 - exp(-k h), the same in both directions of every link (detailed balance:
               a uniform state stays stationary at any h); leaving = m q. An earlier version used 1 - exp(-m k h)
               split evenly, whose per-link rate depends on the neighbour count m and biased boundary voxels. */
            double q = 1 - exp(-hop[i] * h);
            if (m * q > 1) q = 1.0 / m;
            int64_t L = binom(g, n, m * q); c->draws++;
            mv[(size_t)v * N + i] -= L; c->hops += L;
            for (int q = 0; q < m && L; ++q) {   /* even split over the neighbours: sequential binomials */
                int64_t k = q == m - 1 ? L : binom(g, L, 1.0 / (m - q));
                if (q < m - 1) c->draws++;
                mv[(size_t)nbr[v * 6 + q] * N + i] += k; L -= k;
            }
        }
    }
    for (int q = 0; q < V * N; ++q) x[q] += mv[q];
}

int main(int argc, char **argv) {
    if (argc < 6) die("usage: spatial_os INPUT T NTRAJ SEED DT [THREADS]");
    load(argv[1]);
    double T = atof(argv[2]), DT = atof(argv[5]); int K = atoi(argv[3]); uint64_t seed = strtoull(argv[4], NULL, 10);
#ifdef _OPENMP
    if (argc > 6) omp_set_num_threads(atoi(argv[6]));
    double w0 = omp_get_wtime();
#endif
    int steps = (int)ceil(T / DT - 1e-9);
    double *sum = calloc((size_t)V * N, sizeof(double)), *sq = calloc((size_t)V * N, sizeof(double));
    Cnt tot = {0};
    int MB = mom_batches();
    Mom *mom = mom_new(MB * V * N);
    #pragma omp parallel
    {
        int64_t *x = malloc(sizeof(int64_t) * V * N), *mv = malloc(sizeof(int64_t) * V * N);
        double *a = malloc(sizeof(double) * M), *ls = calloc((size_t)V * N, sizeof(double)), *lq = calloc((size_t)V * N, sizeof(double));
        Cnt c = {0};
        Mom *lm = mom_new(MB * V * N);
        #pragma omp for schedule(dynamic, 4)
        for (int k = 0; k < K; ++k) {
            Rng g; seed_rng(&g, seed * 1000003ull + (uint64_t)k);
            for (int q = 0; q < V * N; ++q) x[q] = x0[q];
            for (int s = 0; s < steps; ++s) {
                double h = fmin(DT, T - s * DT);
                diffuse(x, mv, h / 2, &g, &c);
                for (int v = 0; v < V; ++v) react(x, v, h, &g, a, &c);
                diffuse(x, mv, h / 2, &g, &c);
            }
            for (int q = 0; q < V * N; ++q) { ls[q] += (double)x[q]; lq[q] += (double)x[q] * (double)x[q]; mom_add(&lm[(size_t)(k % MB) * V * N + q], (double)x[q]); }
        }
        #pragma omp critical
        {
            for (int q = 0; q < V * N; ++q) { sum[q] += ls[q]; sq[q] += lq[q]; }
            mom_merge_all(mom, lm, MB * V * N);
            tot.rx_events += c.rx_events; tot.hops += c.hops; tot.draws += c.draws;
        }
        free(x); free(mv); free(a); free(ls); free(lq); free(lm);
    }
    double wall = 0;
#ifdef _OPENMP
    wall = omp_get_wtime() - w0;
#endif
    printf("{\"M\":%d,\"N\":%d,\"V\":%d,\"T\":%g,\"dt\":%g,\"trajectories\":%d,\"wall_s\":%.3f,\"reaction_events_per_traj\":%.6g,"
           "\"hops_per_traj\":%.6g,\"binomial_draws_per_traj\":%.6g,\"normal_approx_draws\":%lld,\"mean\":[",
           M, N, V, T, DT, K, wall, (double)tot.rx_events / K, (double)tot.hops / K, (double)tot.draws / K, NORMAL_APPROX);
    for (int q = 0; q < V * N; ++q) printf("%s%.8g", q ? "," : "", sum[q] / K);
    printf("],\"var\":[");
    for (int q = 0; q < V * N; ++q) { double m = sum[q] / K; printf("%s%.8g", q ? "," : "", sq[q] / K - m * m); }
    printf("]");
    if (mom_wanted()) mom_print_b(stdout, mom, V * N, MB);
    printf("}\n");
    return 0;
}
