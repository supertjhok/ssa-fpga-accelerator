/* voxel_lane: C model of the board's voxel-slot lane for operator-split RDME (docs/supervisor_scope.md S3, tier 2
 * items 6-7; docs/work_plan.md W6). Not RTL-exact yet: it fixes the algorithm and number formats the RTL will
 * implement, measures their accuracy on the spatial harness, and counts cycles, so the image can be sized
 * before it is built (as stage 1 did for Design A).
 *
 * The lane. A Design A lane's 64 slots run one trajectory's 64 voxels (slot = voxel; 4^3 fits one lane). Each
 * Strang step D(h/2) R(h) D(h/2):
 *   R: every slot runs the exact direct method of the base network until the step boundary (W5's per-slot
 *      timeline stop), then pauses. The lane interleaves its slots, so a slot gets one turn every SLOTS
 *      cycles: the phase lasts SLOTS * (max over slots of its events + 1) cycles plus the pipeline drain.
 *   D: a diffusion unit with S samplers reads the paused slots' counts through a port into the count memory,
 *      draws the leavers of every (voxel, species) and their split among the face neighbours, and writes the
 *      counts back; the slots resume.
 *
 * The sampler (hardware form). Binomial(n, p), p in 24-bit fixed point (the ARM precomputes per species and
 * step length q = 1 - exp(-k h) and the leave probability m q, and ln(1 - p) for the geometric method):
 *   n <= NB:            TAB 0: n Bernoulli trials, one 32-bit uniform each (n cycles);
 *                       TAB 1: inversion of one 32-bit uniform against a CDF table of Bin(n, p) (one cycle: the
 *                       ARM writes, per species and step length, the 32-bit CDFs for n = 0..NB; the splits'
 *                       p = 1/m are constants, so their tables are fixed);
 *   n p <= MU0:         exact by geometric skips: gaps G = floor(-ln U / -ln(1 - p)), successes = the number of
 *                       cumulative gaps that stay inside n (k + 1 draws of the lane's -ln unit, one a cycle);
 *   otherwise:          normal approximation round(n p + z sqrt(n p (1 - p)) [+ (1 - 2p)(z^2 - 1)/6]), z from a
 *                       2^ZB-entry inverse normal table with linear interpolation (one cycle, pipelined); the
 *                       bracketed Cornish-Fisher skew term (CF 1, default) costs one multiply-add and makes the
 *                       approximation usable from a mean of about 10 instead of 40.
 *   Splits among the m neighbours are sequential binomials with p = 1 / (m - i) (exact constants).
 * Uniforms: xoroshiro128** (the lane's generator), 32-bit; -ln U as in the lane (the model uses double -log;
 * the lane's unit is accurate to ~1e-7 relative, stage1 docs).
 *
 * Input: study/spatial_os.c's format (study/spatial.py os_input). Plain lattices only in this model.
 * Usage: voxel_lane INPUT T NTRAJ SEED DT [NB 16] [MU0 40] [ZB 10] [S 1] [SLOTS 64] [THREADS] [TAB 0] [CF 1] > out.json
 * Diffusion cycles per half step: TAB 0 counts reads, draws and write-back serially, shared over S samplers;
 * TAB 1 pipelines them: max(V N reads, draw cycles / S) + V N (the moves accumulate in a second memory, merged
 * in one pass).
 * Output JSON: per-voxel-species mean and variance at T (as spatial_os), reaction events, draws by method,
 * and cycles per trajectory by phase.
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

typedef struct { int nre, rs[2], rn[2], nnet, ns[4], nd[4]; double c; char *in; } Rx;
static int M, N, V, D, shape[3], *x0, *nbr, *nnb;
static double *hop;
static Rx *R;
static int NB = 16, ZB = 10, S = 1, SLOTS = 64, TAB = 0, CF = 1;
static double MU0 = 40;
static double *ZTAB;   /* inverse normal CDF at the bin edges i / 2^ZB, i = 0..2^ZB (ends at 1/4 and 1 - 1/4 bin) */

static void die(const char *m) { fprintf(stderr, "voxel_lane: %s\n", m); exit(2); }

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
        for (int k = 0; k < r->nre; ++k) if (fscanf(f, "%d %d", &r->rs[k], &r->rn[k]) != 2 || r->rn[k] > 2) die("bad reactant");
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

typedef struct { uint64_t s[2]; } Rng;   /* xoroshiro128** */
static inline uint64_t rotl(uint64_t v, int k) { return (v << k) | (v >> (64 - k)); }
static inline uint64_t nxt(Rng *g) {
    uint64_t s0 = g->s[0], s1 = g->s[1], r = rotl(s0 * 5, 7) * 9;
    s1 ^= s0; g->s[0] = rotl(s0, 24) ^ s1 ^ (s1 << 16); g->s[1] = rotl(s1, 37);
    return r;
}
static inline double u32(Rng *g) { return ((double)(nxt(g) >> 32) + 0.5) * 0x1.0p-32; }   /* (0, 1), 32 bits */
static void seed_rng(Rng *g, uint64_t seed) {
    for (int i = 0; i < 2; ++i) {
        seed += 0x9E3779B97F4A7C15ull;
        uint64_t z = seed;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
        g->s[i] = z ^ (z >> 31);
    }
}
static inline double fix24(double p) { return floor(p * 16777216.0 + 0.5) / 16777216.0; }

/* inverse normal CDF (Acklam's rational approximation, |rel err| < 1.2e-9): for the table only */
static double qnorm(double p) {
    static const double a[] = {-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02, 1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00};
    static const double b[] = {-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02, 6.680131188771972e+01, -1.328068155288572e+01};
    static const double c[] = {-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00, -2.549671010224127e+00, 4.374664141464968e+00, 2.938163982698783e+00};
    static const double d[] = {7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00, 3.754408661907416e+00};
    double q, r;
    if (p < 0.02425) { q = sqrt(-2 * log(p)); return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1); }
    if (p > 1 - 0.02425) { q = sqrt(-2 * log(1 - p)); return -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1); }
    q = p - 0.5; r = q * q;
    return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1);
}
static double znorm(Rng *g) {   /* table with linear interpolation: the top ZB bits pick the bin, the next 16 the
                                   position in it. (An earlier version put the entries at bin centres and so
                                   shifted every z by half a bin: mean +0.003, which the sequential splits
                                   turned into a drift towards each voxel's first neighbour.) */
    uint32_t u = (uint32_t)(nxt(g) >> 32);
    int i = (int)(u >> (32 - ZB));
    double w = ((double)((u >> (16 - ZB)) & 0xFFFF) + 0.5) / 65536.0;
    return ZTAB[i] + w * (ZTAB[i + 1] - ZTAB[i]);
}

typedef struct { long long ev, bern, geo, nrm, draws, rcyc, dcyc, steps; } Cnt;

/* Binomial(n, p) as the hardware does it; adds its sampler cycles to *cyc */
static int64_t binom_hw(Rng *g, int64_t n, double p, Cnt *c, long long *cyc) {
    if (n <= 0 || p <= 0) return 0;
    if (p >= 1) return n;
    c->draws++;
    if (n <= NB) {
        int64_t k = 0;
        if (TAB) {   /* inversion against the 32-bit CDF (the table entry the ARM would write) */
            uint32_t u = (uint32_t)(nxt(g) >> 32);
            double f = 0, pk = pow(1 - p, (double)n);
            for (k = 0; k < n; ++k) {
                f += pk;
                if ((double)u < floor(f * 4294967296.0)) break;
                pk *= (double)(n - k) / (k + 1) * p / (1 - p);
            }
            (*cyc)++;
        } else {
            for (int64_t i = 0; i < n; ++i) k += u32(g) < p;
            *cyc += n;
        }
        c->bern++; return k;
    }
    int flip = p > 0.5; double q = flip ? 1 - p : p, mu = n * q;
    int64_t k;
    if (mu <= MU0) {   /* geometric skips: successes at cumulative positions G1 + 1, G1 + G2 + 2, ... <= n */
        double lq = -log1p(-q);
        int64_t pos = 0; k = 0;
        for (;;) {
            (*cyc)++;
            pos += (int64_t)floor(-log(u32(g)) / lq) + 1;
            if (pos > n) break;
            k++;
        }
        c->geo++;
    } else {
        double z = znorm(g);
        k = (int64_t)floor(mu + z * sqrt(mu * (1 - q)) + (CF ? (1 - 2 * q) * (z * z - 1) / 6 : 0) + 0.5);
        if (k < 0) k = 0;
        if (k > n) k = n;
        c->nrm++; (*cyc)++;
    }
    return flip ? n - k : k;
}

static inline double prop(const Rx *r, const int64_t *x) {
    double a = r->c;
    for (int k = 0; k < r->nre; ++k) { double v = (double)x[r->rs[k]]; a *= (r->rn[k] == 2) ? v * (v - 1) * 0.5 : v; }
    return a > 0 ? a : 0;
}

/* one slot's reactions over the step; returns its events */
static long long react(int64_t *x, int v, double h, Rng *g, double *a) {
    int64_t *xv = x + (size_t)v * N;
    double t = 0; long long ev = 0;
    for (;;) {
        double a0 = 0;
        for (int j = 0; j < M; ++j) { a[j] = R[j].in[v] ? prop(&R[j], xv) : 0; a0 += a[j]; }
        if (a0 <= 0) return ev;
        t += -log(u32(g)) / a0;
        if (t >= h) return ev;
        double r = u32(g) * a0, s = 0; int j = M - 1;
        for (int q = 0; q < M; ++q) { s += a[q]; if (s > r) { j = q; break; } }
        for (int k = 0; k < R[j].nnet; ++k) xv[R[j].ns[k]] += R[j].nd[k];
        ev++;
    }
}

static void diffuse(int64_t *x, int64_t *mv, double h, Rng *g, Cnt *c) {
    memset(mv, 0, sizeof(int64_t) * V * N);
    long long cyc = 0;
    for (int v = 0; v < V; ++v) {
        int m = nnb[v];
        for (int i = 0; i < N; ++i) {
            if (!TAB) cyc++;                               /* read the count */
            int64_t n = x[(size_t)v * N + i];
            if (!n || hop[i] <= 0 || !m) continue;
            double q = 1 - exp(-hop[i] * h);
            if (m * q > 1) q = 1.0 / m;
            int64_t L = binom_hw(g, n, fix24(m * q), c, &cyc);
            mv[(size_t)v * N + i] -= L;
            for (int u = 0; u < m && L; ++u) {
                int64_t k = u == m - 1 ? L : binom_hw(g, L, 1.0 / (m - u), c, &cyc);
                mv[(size_t)nbr[v * 6 + u] * N + i] += k; L -= k;
            }
        }
    }
    for (int q = 0; q < V * N; ++q) x[q] += mv[q];
    if (TAB) {
        long long d = (cyc + S - 1) / S;
        c->dcyc += (d > V * N ? d : V * N) + V * N;
    } else
        c->dcyc += (cyc + S - 1) / S + 2 * V * N / S;    /* the samplers share the draws; write-back */
}

int main(int argc, char **argv) {
    if (argc < 6) die("usage: voxel_lane INPUT T NTRAJ SEED DT [NB] [MU0] [ZB] [S] [SLOTS] [THREADS]");
    load(argv[1]);
    double T = atof(argv[2]), DT = atof(argv[5]); int K = atoi(argv[3]); uint64_t seed = strtoull(argv[4], NULL, 10);
    if (argc > 6) NB = atoi(argv[6]);
    if (argc > 7) MU0 = atof(argv[7]);
    if (argc > 8) ZB = atoi(argv[8]);
    if (argc > 9) S = atoi(argv[9]);
    if (argc > 10) SLOTS = atoi(argv[10]);
    if (V > SLOTS) die("more voxels than slots (a lattice over several lanes needs a face exchange: not modelled)");
#ifdef _OPENMP
    if (argc > 11) omp_set_num_threads(atoi(argv[11]));
#endif
    if (argc > 12) TAB = atoi(argv[12]);
    if (argc > 13) CF = atoi(argv[13]);
#ifdef _OPENMP
    double w0 = omp_get_wtime();
#endif
    ZTAB = malloc(sizeof(double) * ((1 << ZB) + 1));
    for (int i = 0; i <= (1 << ZB); ++i) ZTAB[i] = qnorm((i == 0 ? 0.25 : i == (1 << ZB) ? (1 << ZB) - 0.25 : i) / (double)(1 << ZB));
    int steps = (int)ceil(T / DT - 1e-9);
    const int DRAIN = 40;                                  /* pipeline drain at a pause (cycles) */
    double *sum = calloc((size_t)V * N, sizeof(double)), *sq = calloc((size_t)V * N, sizeof(double));
    Cnt tot = {0};
    #pragma omp parallel
    {
        int64_t *x = malloc(sizeof(int64_t) * V * N), *mv = malloc(sizeof(int64_t) * V * N);
        double *a = malloc(sizeof(double) * M), *ls = calloc((size_t)V * N, sizeof(double)), *lq = calloc((size_t)V * N, sizeof(double));
        Cnt c = {0};
        #pragma omp for schedule(dynamic, 4)
        for (int k = 0; k < K; ++k) {
            Rng g; seed_rng(&g, seed * 1000003ull + (uint64_t)k);
            for (int q = 0; q < V * N; ++q) x[q] = x0[q];
            for (int s = 0; s < steps; ++s) {
                double h = fmin(DT, T - s * DT);
                diffuse(x, mv, h / 2, &g, &c);
                long long mx = 0;
                for (int v = 0; v < V; ++v) { long long e = react(x, v, h, &g, a); c.ev += e; if (e > mx) mx = e; }
                c.rcyc += (long long)SLOTS * (mx + 1) + DRAIN;
                diffuse(x, mv, h / 2, &g, &c);
                c.steps++;
            }
            for (int q = 0; q < V * N; ++q) { ls[q] += (double)x[q]; lq[q] += (double)x[q] * (double)x[q]; }
        }
        #pragma omp critical
        {
            for (int q = 0; q < V * N; ++q) { sum[q] += ls[q]; sq[q] += lq[q]; }
            tot.ev += c.ev; tot.bern += c.bern; tot.geo += c.geo; tot.nrm += c.nrm; tot.draws += c.draws;
            tot.rcyc += c.rcyc; tot.dcyc += c.dcyc; tot.steps += c.steps;
        }
        free(x); free(mv); free(a); free(ls); free(lq);
    }
    double wall = 0;
#ifdef _OPENMP
    wall = omp_get_wtime() - w0;
#endif
    printf("{\"M\":%d,\"N\":%d,\"V\":%d,\"T\":%g,\"dt\":%g,\"trajectories\":%d,\"nb\":%d,\"mu0\":%g,\"zb\":%d,\"samplers\":%d,\"slots\":%d,\"tab\":%d,\"cf\":%d,"
           "\"wall_s\":%.3f,\"reaction_events_per_traj\":%.6g,\"draws_per_traj\":%.6g,\"bernoulli_draws_per_traj\":%.6g,"
           "\"geometric_draws_per_traj\":%.6g,\"normal_draws_per_traj\":%.6g,\"reaction_cycles_per_traj\":%.6g,"
           "\"diffusion_cycles_per_traj\":%.6g,\"cycles_per_traj\":%.6g,\"mean\":[",
           M, N, V, T, DT, K, NB, MU0, ZB, S, SLOTS, TAB, CF, wall, (double)tot.ev / K, (double)tot.draws / K, (double)tot.bern / K,
           (double)tot.geo / K, (double)tot.nrm / K, (double)tot.rcyc / K, (double)tot.dcyc / K, (double)(tot.rcyc + tot.dcyc) / K);
    for (int q = 0; q < V * N; ++q) printf("%s%.8g", q ? "," : "", sum[q] / K);
    printf("],\"var\":[");
    for (int q = 0; q < V * N; ++q) { double m = sum[q] / K; printf("%s%.8g", q ? "," : "", sq[q] / K - m * m); }
    printf("]}\n");
    return 0;
}
