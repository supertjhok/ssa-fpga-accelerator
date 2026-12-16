/* netstat: instrumented exact simulation (RSSA) of a reaction network, for the large-network and
 * approximation study (study/README.md). Double precision; NOT the bit-exact lane model.
 *
 * Engine: RSSA (Thanh, Priami, Zunino 2014), optionally with fluctuation intervals SHARED by an
 * ensemble of K trajectories that advance round-robin, one candidate each per turn, as hardware
 * slots would (the SRSSA question of docs/design_space.md section 4). K = 1 is plain RSSA.
 *
 * Measures, aggregated over E independent ensembles (one per OpenMP task):
 *   - candidates, acceptance, quick acceptance (u <= a_lo/a_hi, no exact propensity needed)
 *   - interval exits and bound recomputations per event
 *   - DM update work: propensities a direct method would recompute per event
 *   - firing count of every reaction (how concentrated the events are)
 *   - at sample times: CGP tau-leap step (expected events per leap), copy-number profile
 *
 * Usage: netstat MODEL.txt T K E SEED DELTA WMIN EPS NSAMP [THREADS] [NWIN] > out.json
 *   NWIN       > 0 (with K = 1): reverse-pair flux per window of T/NWIN (near-equilibrium event share)
 *   MODEL.txt  "M N", x0 (N values), then per reaction: c nreac (s n)* nnet (s d)*
 *   DELTA      relative interval half-width (0.1);  WMIN  minimum half-width in molecules
 *   EPS        tau-leap accuracy (0.03);  NSAMP  sample times per trajectory over (0, T]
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
static int M, N, *x0, *dep_off, *dep, *hor;   /* dep: species -> reactions using it; hor: highest order */
static Rx *R;

static void die(const char *m) { fprintf(stderr, "netstat: %s\n", m); exit(2); }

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
        for (int k = 0; k < r->nre; ++k) if (fscanf(f, "%d %d", &r->rs[k], &r->rn[k]) != 2) die("bad reactant");
        if (fscanf(f, "%d", &r->nnet) != 1) die("bad net");
        r->ns = malloc(sizeof(int) * (r->nnet + 1)); r->nd = malloc(sizeof(int) * (r->nnet + 1));
        for (int k = 0; k < r->nnet; ++k) if (fscanf(f, "%d %d", &r->ns[k], &r->nd[k]) != 2) die("bad change");
    }
    fclose(f);
    int *cnt = calloc(N + 1, sizeof(int));
    hor = calloc(N, sizeof(int));
    for (int j = 0; j < M; ++j) {
        int ord = 0;
        for (int k = 0; k < R[j].nre; ++k) ord += R[j].rn[k];
        for (int k = 0; k < R[j].nre; ++k) {
            int s = R[j].rs[k];
            cnt[s + 1]++;
            int o = (R[j].rn[k] == 2) ? 3 : ord;   /* 3 marks "2A" for the CGP g_i */
            if (o > hor[s]) hor[s] = o;
        }
    }
    dep_off = calloc(N + 1, sizeof(int));
    for (int i = 0; i < N; ++i) dep_off[i + 1] = dep_off[i] + cnt[i + 1];
    dep = malloc(sizeof(int) * (dep_off[N] + 1));
    int *fill = calloc(N, sizeof(int));
    for (int j = 0; j < M; ++j)
        for (int k = 0; k < R[j].nre; ++k) { int s = R[j].rs[k]; dep[dep_off[s] + fill[s]++] = j; }
    free(cnt); free(fill);
}

static inline double prop(const Rx *r, const int64_t *x) {
    double a = r->c;
    for (int k = 0; k < r->nre; ++k) {
        double v = (double)x[r->rs[k]];
        a *= (r->rn[k] == 2) ? v * (v - 1) * 0.5 : v;
    }
    return a > 0 ? a : 0;
}

/* xoshiro256** */
typedef struct { uint64_t s[4]; } Rng;
static inline uint64_t rotl(uint64_t v, int k) { return (v << k) | (v >> (64 - k)); }
static inline uint64_t nxt(Rng *g) {
    uint64_t *s = g->s, r = rotl(s[1] * 5, 7) * 9, t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45);
    return r;
}
static inline double unif(Rng *g) { return ((nxt(g) >> 11) + 0.5) * 0x1.0p-53; }  /* (0,1) */
static void seed_rng(Rng *g, uint64_t seed) {
    for (int i = 0; i < 4; ++i) {
        seed += 0x9E3779B97F4A7C15ull;
        uint64_t z = seed;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
        g->s[i] = z ^ (z >> 31);
    }
}

/* Sum tree over a_hi: leaves at [P, 2P), node n = n*2 + n*2+1 (recomputed, so no drift). */
typedef struct { int P; double *t; } Tree;
static void tree_init(Tree *T, int n) { T->P = 1; while (T->P < n) T->P <<= 1; T->t = calloc(2 * T->P, sizeof(double)); }
static inline void tree_set(Tree *T, int j, double v) {
    int n = T->P + j; T->t[n] = v;
    for (n >>= 1; n; n >>= 1) T->t[n] = T->t[2 * n] + T->t[2 * n + 1];
}
static inline int tree_pick(const Tree *T, double r) {   /* r in [0, total) */
    int n = 1;
    while (n < T->P) { double l = T->t[2 * n]; if (r < l) n = 2 * n; else { r -= l; n = 2 * n + 1; } }
    return n - T->P;
}

#define NB 40   /* log2 histogram buckets */
typedef struct {
    long long events, cand, quick, exits, bupd, dm_upd, absorbed, samples, low10, low100, nzspec;
    long long tau_hist[NB], tau_ge10, tau_ge100, crit_rx;
    double tau_sum_log;
    int64_t maxcount;
    double *xsum, *xsq;
    Mom *mom;
    long long *fires, *fires_h1;   /* per reaction: all, and first half of [0, T] */
    long long pair_gross, pair_net, unpaired, hi_r[3], hi_a[3];   /* hi_*: events with all reactants (r) / all touched species (a) >= 10, 100, 1000 */
} Stats;

static void stats_init(Stats *s) { memset(s, 0, sizeof *s); s->fires = calloc(M, sizeof(long long)); s->fires_h1 = calloc(M, sizeof(long long)); s->xsum = calloc(N, sizeof(double)); s->xsq = calloc(N, sizeof(double)); s->mom = mom_new(N); }

static double DELTA, EPS; static int WMIN;
/* Reverse-pair analysis (K = 1 only): reactions grouped by net change; group g pairs with RG[g], the group with
   the opposite net change (-1 if none). Per trajectory and per window of T/NWIN, firings are summed per group;
   a pair contributes |forward - reverse| net events and forward + reverse gross events. */
static int NWIN, NG, *GID, *RG;
static const int *KEYJ;
static int cmp_key(const void *p, const void *q) {
    const Rx *a = &R[*(const int *)p], *b = &R[*(const int *)q];
    if (a->nnet != b->nnet) return a->nnet - b->nnet;
    for (int k = 0; k < a->nnet; ++k) {
        if (a->ns[k] != b->ns[k]) return a->ns[k] - b->ns[k];
        if (a->nd[k] != b->nd[k]) return a->nd[k] - b->nd[k];
    }
    return 0;
}
static void make_groups(void) {
    int *ix = malloc(sizeof(int) * M), *first = malloc(sizeof(int) * (M + 1));
    for (int j = 0; j < M; ++j) ix[j] = j;
    qsort(ix, M, sizeof(int), cmp_key);
    GID = malloc(sizeof(int) * M);
    NG = 0;
    for (int q = 0; q < M; ++q) {
        if (q == 0 || cmp_key(&ix[q - 1], &ix[q]) != 0) first[NG++] = ix[q];
        GID[ix[q]] = NG - 1;
    }
    RG = malloc(sizeof(int) * NG);
    /* the negation of group g's key, found by binary search over the groups' representatives (sorted) */
    Rx neg; neg.ns = malloc(sizeof(int) * 4); neg.nd = malloc(sizeof(int) * 4);
    for (int g = 0; g < NG; ++g) {
        const Rx *a = &R[first[g]];
        neg.nnet = a->nnet;
        for (int k = 0; k < a->nnet; ++k) { neg.ns[k] = a->ns[k]; neg.nd[k] = -a->nd[k]; }
        int lo = 0, hi = NG - 1; RG[g] = -1;
        while (lo <= hi) {
            int mid = (lo + hi) / 2;
            const Rx *b = &R[first[mid]];
            int c = 0;
            if (neg.nnet != b->nnet) c = neg.nnet - b->nnet;
            else for (int k = 0; k < neg.nnet && !c; ++k) c = neg.ns[k] != b->ns[k] ? neg.ns[k] - b->ns[k] : neg.nd[k] - b->nd[k];
            if (!c) { RG[g] = mid; break; }
            if (c < 0) hi = mid - 1; else lo = mid + 1;
        }
        if (neg.nnet == 0) RG[g] = -1;
    }
    (void)KEYJ;
    free(ix); free(first); free(neg.ns); free(neg.nd);
}

static void interval(int64_t lo_x, int64_t hi_x, int64_t *lo, int64_t *hi) {
    int64_t w_lo = (int64_t)floor(DELTA * (double)lo_x), w_hi = (int64_t)ceil(DELTA * (double)hi_x);
    if (w_lo < WMIN) w_lo = WMIN;
    if (w_hi < WMIN) w_hi = WMIN;
    *lo = lo_x - w_lo; if (*lo < 0) *lo = 0;
    *hi = hi_x + w_hi;
}

/* CGP 2006 tau selection (non-critical reactions, n_c = 10) at state x; returns a0 * tau. */
static double cgp_events(const int64_t *x, double *a, double *mu, double *sg, long long *ncrit) {
    double a0 = 0;
    for (int j = 0; j < M; ++j) { a[j] = prop(&R[j], x); a0 += a[j]; }
    if (a0 <= 0) return 0;
    for (int i = 0; i < N; ++i) mu[i] = sg[i] = 0;
    double a0nc = 0;
    for (int j = 0; j < M; ++j) {
        if (a[j] <= 0) continue;
        int64_t L = INT64_MAX;
        for (int k = 0; k < R[j].nnet; ++k) if (R[j].nd[k] < 0) { int64_t l = x[R[j].ns[k]] / -R[j].nd[k]; if (l < L) L = l; }
        if (L < 10) { (*ncrit)++; continue; }
        a0nc += a[j];
        for (int k = 0; k < R[j].nnet; ++k) { double d = R[j].nd[k]; mu[R[j].ns[k]] += d * a[j]; sg[R[j].ns[k]] += d * d * a[j]; }
    }
    double tau = INFINITY;
    for (int i = 0; i < N; ++i) {
        if (mu[i] == 0 && sg[i] == 0) continue;
        double xi = (double)x[i], g = 1;
        if (hor[i] == 2) g = 2; else if (hor[i] == 3) g = xi > 1 ? 2 + 1 / (xi - 1) : 3;
        double b = fmax(EPS * xi / g, 1.0);
        if (mu[i] != 0) tau = fmin(tau, b / fabs(mu[i]));
        if (sg[i] != 0) tau = fmin(tau, b * b / sg[i]);
    }
    (void)a0nc;
    return isinf(tau) ? 1e30 : a0 * tau;
}

static void flush(long long *g, Stats *st) {
    for (int a = 0; a < NG; ++a) {
        long long fa = g[a];
        int b = RG[a];
        if (b < 0) { st->unpaired += fa; continue; }
        if (b < a) continue;   /* counted from the lower group */
        long long fb = g[b];
        st->pair_gross += fa + fb;
        st->pair_net += fa > fb ? fa - fb : fb - fa;
    }
    memset(g, 0, sizeof(long long) * NG);
}

static void run_ensemble(int K, double T, uint64_t seed, int nsamp, Stats *st) {
    Rng g; seed_rng(&g, seed);
    int64_t *x = malloc(sizeof(int64_t) * (size_t)K * N);
    double *t = malloc(sizeof(double) * K), *nexts = malloc(sizeof(double) * K);
    char *done = calloc(K, 1);
    int64_t *lo = malloc(sizeof(int64_t) * N), *hi = malloc(sizeof(int64_t) * N);
    int64_t *xlo = malloc(sizeof(int64_t) * N), *xhi = malloc(sizeof(int64_t) * N);
    double *alo = malloc(sizeof(double) * M);
    double *a = malloc(sizeof(double) * M), *mu = malloc(sizeof(double) * N), *sg = malloc(sizeof(double) * N);
    Tree tr; tree_init(&tr, M);
    for (int k = 0; k < K; ++k) { for (int i = 0; i < N; ++i) x[(size_t)k * N + i] = x0[i]; t[k] = 0; nexts[k] = T / nsamp; }
    for (int i = 0; i < N; ++i) interval(x0[i], x0[i], &lo[i], &hi[i]);
    for (int j = 0; j < M; ++j) {
        for (int k = 0; k < R[j].nre; ++k) { xlo[R[j].rs[k]] = lo[R[j].rs[k]]; xhi[R[j].rs[k]] = hi[R[j].rs[k]]; }
        alo[j] = prop(&R[j], xlo); tree_set(&tr, j, prop(&R[j], xhi));
    }
    long long *gcur = (NWIN > 0 && K == 1) ? calloc(NG, sizeof(long long)) : NULL;
    double wend = T / (NWIN > 0 ? NWIN : 1);
    int live = K;
    while (live) {
        for (int k = 0; k < K; ++k) {
            if (done[k]) continue;
            int64_t *xk = x + (size_t)k * N;
            double a0hi = tr.t[1];
            double dt = a0hi > 0 ? -log(unif(&g)) / a0hi : INFINITY;
            double tn = t[k] + dt;
            while (nexts[k] <= T && nexts[k] <= tn) {   /* state is constant up to tn */
                st->samples++;
                double e = cgp_events(xk, a, mu, sg, &st->crit_rx);
                int b = e >= 1 ? (int)log2(e) + 1 : 0; if (b >= NB) b = NB - 1;
                st->tau_hist[b]++; st->tau_sum_log += log(e > 1e-30 ? e : 1e-30);
                if (e >= 10) st->tau_ge10++;
                if (e >= 100) st->tau_ge100++;
                for (int i = 0; i < N; ++i) {
                    if (xk[i] > st->maxcount) st->maxcount = xk[i];
                    if (xk[i] > 0) { st->nzspec++; if (xk[i] < 10) st->low10++; if (xk[i] < 100) st->low100++; }
                }
                nexts[k] += T / nsamp;
            }
            if (tn >= T) {
                if (isinf(dt)) st->absorbed++;
                done[k] = 1; live--; t[k] = T;
                if (gcur) flush(gcur, st);
                for (int i = 0; i < N; ++i) { st->xsum[i] += (double)xk[i]; st->xsq[i] += (double)xk[i] * (double)xk[i]; mom_add(&st->mom[i], (double)xk[i]); }
                continue;
            }
            t[k] = tn;
            st->cand++;
            int j = tree_pick(&tr, unif(&g) * a0hi);
            double ahi = tr.t[tr.P + j], u = unif(&g);
            if (u * ahi <= alo[j]) st->quick++;
            else if (u * ahi > prop(&R[j], xk)) continue;   /* rejected: time already advanced */
            st->events++; st->fires[j]++;
            {
                int okr[3] = {1, 1, 1}, oka[3] = {1, 1, 1};
                static const int thr[3] = {10, 100, 1000};
                for (int m = 0; m < R[j].nre; ++m) for (int q = 0; q < 3; ++q) if (xk[R[j].rs[m]] < thr[q]) { okr[q] = 0; oka[q] = 0; }
                for (int m = 0; m < R[j].nnet; ++m) for (int q = 0; q < 3; ++q) if (xk[R[j].ns[m]] < thr[q]) oka[q] = 0;
                for (int q = 0; q < 3; ++q) { st->hi_r[q] += okr[q]; st->hi_a[q] += oka[q]; }
            }
            if (gcur) {
                while (tn >= wend) { flush(gcur, st); wend += T / NWIN; }
                gcur[GID[j]]++;
            }
            if (tn < T / 2) st->fires_h1[j]++;
            for (int q = 0; q < R[j].nnet; ++q) {
                int s = R[j].ns[q];
                xk[s] += R[j].nd[q];
                st->dm_upd += dep_off[s + 1] - dep_off[s];
                if (xk[s] >= lo[s] && xk[s] <= hi[s]) continue;
                /* exit: the shared interval must cover every live trajectory's count */
                st->exits++;
                int64_t mn = xk[s], mx = xk[s];
                for (int k2 = 0; k2 < K; ++k2) {
                    if (done[k2]) continue;
                    int64_t v = x[(size_t)k2 * N + s];
                    if (v < mn) mn = v;
                    if (v > mx) mx = v;
                }
                interval(mn, mx, &lo[s], &hi[s]);
                for (int d = dep_off[s]; d < dep_off[s + 1]; ++d) {
                    int r = dep[d];
                    for (int m = 0; m < R[r].nre; ++m) { xlo[R[r].rs[m]] = lo[R[r].rs[m]]; xhi[R[r].rs[m]] = hi[R[r].rs[m]]; }
                    alo[r] = prop(&R[r], xlo); tree_set(&tr, r, prop(&R[r], xhi));
                    st->bupd++;
                }
            }
        }
    }
    free(gcur); free(x); free(t); free(nexts); free(done); free(lo); free(hi); free(xlo); free(xhi); free(alo); free(a); free(mu); free(sg); free(tr.t);
}

static const long long *H1;
static int cmp_h1(const void *p, const void *q) { long long a = H1[*(const int *)p], b = H1[*(const int *)q]; return (a < b) - (a > b); }
static int cmp_desc(const void *p, const void *q) { long long a = *(const long long *)p, b = *(const long long *)q; return (a < b) - (a > b); }

int main(int argc, char **argv) {
    if (argc < 10) die("usage: netstat MODEL.txt T K E SEED DELTA WMIN EPS NSAMP [THREADS]");
    load(argv[1]);
    double T = atof(argv[2]); int K = atoi(argv[3]), E = atoi(argv[4]);
    make_groups();
    uint64_t seed = strtoull(argv[5], NULL, 10);
    DELTA = atof(argv[6]); WMIN = atoi(argv[7]); EPS = atof(argv[8]); int nsamp = atoi(argv[9]);
#ifdef _OPENMP
    if (argc > 10) omp_set_num_threads(atoi(argv[10]));
    NWIN = argc > 11 ? atoi(argv[11]) : 0;
    double w0 = omp_get_wtime();
#endif
    Stats tot; stats_init(&tot);
    int MB = mom_batches();
    free(tot.mom); tot.mom = mom_new(MB * N);
    #pragma omp parallel for schedule(dynamic, 1)
    for (int e = 0; e < E; ++e) {
        Stats s; stats_init(&s);
        run_ensemble(K, T, seed * 1000003ull + (uint64_t)e, nsamp, &s);
        #pragma omp critical
        {
            tot.events += s.events; tot.cand += s.cand; tot.quick += s.quick; tot.exits += s.exits; tot.bupd += s.bupd;
            tot.dm_upd += s.dm_upd; tot.absorbed += s.absorbed; tot.samples += s.samples; tot.low10 += s.low10;
            tot.low100 += s.low100; tot.nzspec += s.nzspec; tot.tau_ge10 += s.tau_ge10; tot.tau_ge100 += s.tau_ge100;
            tot.crit_rx += s.crit_rx; tot.tau_sum_log += s.tau_sum_log;
            tot.pair_gross += s.pair_gross; tot.pair_net += s.pair_net; tot.unpaired += s.unpaired;
            for (int q = 0; q < 3; ++q) { tot.hi_r[q] += s.hi_r[q]; tot.hi_a[q] += s.hi_a[q]; }
            if (s.maxcount > tot.maxcount) tot.maxcount = s.maxcount;
            for (int b = 0; b < NB; ++b) tot.tau_hist[b] += s.tau_hist[b];
            for (int j = 0; j < M; ++j) { tot.fires[j] += s.fires[j]; tot.fires_h1[j] += s.fires_h1[j]; }
            for (int i = 0; i < N; ++i) { tot.xsum[i] += s.xsum[i]; tot.xsq[i] += s.xsq[i]; }
            mom_merge_all(tot.mom + (size_t)(e % MB) * N, s.mom, N);
        }
        free(s.mom); free(s.fires); free(s.fires_h1); free(s.xsum); free(s.xsq);
    }
    double wall = 0;
#ifdef _OPENMP
    wall = omp_get_wtime() - w0;
#endif
    /* concentration of events: share of the top-k reactions; and the top-k chosen on the first
       half of [0, T] applied to the second half (is a fixed hot set stable?) */
    long long *srt = malloc(sizeof(long long) * M);
    memcpy(srt, tot.fires, sizeof(long long) * M);
    qsort(srt, M, sizeof(long long), cmp_desc);
    int *idx = malloc(sizeof(int) * M);
    for (int j = 0; j < M; ++j) idx[j] = j;
    H1 = tot.fires_h1;
    qsort(idx, M, sizeof(int), cmp_h1);
    long long h2tot = 0;
    for (int j = 0; j < M; ++j) h2tot += tot.fires[j] - tot.fires_h1[j];
    long long fired = 0;
    for (int j = 0; j < M; ++j) if (tot.fires[j]) fired++;
    printf("{\"M\":%d,\"N\":%d,\"T\":%g,\"K\":%d,\"E\":%d,\"delta\":%g,\"wmin\":%d,\"eps\":%g,\"wall_s\":%.3f,", M, N, T, K, E, DELTA, WMIN, EPS, wall);
    printf("\"trajectories\":%d,\"events\":%lld,\"candidates\":%lld,\"acceptance\":%.6f,\"quick_accept\":%.6f,", K * E, tot.events, tot.cand,
           tot.cand ? (double)tot.events / tot.cand : 0, tot.cand ? (double)tot.quick / tot.cand : 0);
    printf("\"exits_per_event\":%.6g,\"bound_updates_per_event\":%.6g,\"dm_updates_per_event\":%.6g,\"absorbed\":%lld,", tot.events ? (double)tot.exits / tot.events : 0,
           tot.events ? (double)tot.bupd / tot.events : 0, tot.events ? (double)tot.dm_upd / tot.events : 0, tot.absorbed);
    printf("\"reactions_fired\":%lld,\"top_share\":{", fired);
    int ks[] = {1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 4096, 16384};
    int first = 1;
    for (unsigned q = 0; q < sizeof ks / sizeof ks[0]; ++q) {
        if (ks[q] > M) break;
        long long s = 0, s2 = 0;
        for (int j = 0; j < ks[q]; ++j) { s += srt[j]; s2 += tot.fires[idx[j]] - tot.fires_h1[idx[j]]; }
        printf("%s\"%d\":[%.6f,%.6f]", first ? "" : ",", ks[q], tot.events ? (double)s / tot.events : 0, h2tot ? (double)s2 / h2tot : 0);
        first = 0;
    }
    printf("},\"samples\":%lld,\"max_count\":%lld,\"count_bits\":%d,", tot.samples, (long long)tot.maxcount, (int)ceil(log2((double)tot.maxcount + 1)) + 0);
    printf("\"species_lt10\":%.4f,\"species_lt100\":%.4f,", tot.nzspec ? (double)tot.low10 / tot.nzspec : 0, tot.nzspec ? (double)tot.low100 / tot.nzspec : 0);
    printf("\"tau_geomean_events\":%.4g,\"tau_ge10\":%.4f,\"tau_ge100\":%.4f,\"critical_reactions_per_sample\":%.3f,\"tau_hist_log2\":[",
           tot.samples ? exp(tot.tau_sum_log / tot.samples) : 0, tot.samples ? (double)tot.tau_ge10 / tot.samples : 0,
           tot.samples ? (double)tot.tau_ge100 / tot.samples : 0, tot.samples ? (double)tot.crit_rx / tot.samples : 0);
    for (int b = 0; b < NB; ++b) printf("%s%lld", b ? "," : "", tot.tau_hist[b]);
    printf("]");
    {
        double ev = tot.events ? (double)tot.events : 1;
        int paired = 0;
        for (int g = 0; g < NG; ++g) if (RG[g] >= 0) paired++;
        printf(",\"groups\":%d,\"paired_groups\":%d,\"high_copy_events_reactants\":[%.6f,%.6f,%.6f],\"high_copy_events_all\":[%.6f,%.6f,%.6f]",
               NG, paired, tot.hi_r[0] / ev, tot.hi_r[1] / ev, tot.hi_r[2] / ev, tot.hi_a[0] / ev, tot.hi_a[1] / ev, tot.hi_a[2] / ev);
        if (NWIN > 0 && K == 1)
            printf(",\"nwin\":%d,\"pair_event_share\":%.6f,\"pair_net_over_gross\":%.6f,\"net_event_share\":%.6f",
                   NWIN, tot.pair_gross / ev, tot.pair_gross ? (double)tot.pair_net / tot.pair_gross : 0, (tot.pair_net + tot.unpaired) / ev);
    }
    if (getenv("NETSTAT_FIRES")) {   /* per-reaction firing counts, summed over trajectories */
        printf(",\"fires\":[");
        for (int j = 0; j < M; ++j) printf("%s%lld", j ? "," : "", tot.fires[j]);
        printf("]");
    }
    if (N <= 100000) {
        double n = (double)K * E;
        printf(",\"mean\":[");
        for (int i = 0; i < N; ++i) printf("%s%.6g", i ? "," : "", tot.xsum[i] / n);
        printf("],\"var\":[");
        for (int i = 0; i < N; ++i) { double mm = tot.xsum[i] / n; printf("%s%.6g", i ? "," : "", tot.xsq[i] / n - mm * mm); }
        printf("]");
    }
    if (mom_wanted()) mom_print_b(stdout, tot.mom, N, MB);
    printf("}\n");
    return 0;
}
