/* Central moments up to the 4th, accumulated online and merged exactly (Pébay 2008, SAND2008-6212;
 * the same update as Terriberry's). Shared by every engine, so the supervisor can merge ensembles
 * run on different engines without keeping trajectories.
 *
 * For each value it keeps n, the mean and the central sums M2 = Σ(x-mean)^2, M3, M4. These avoid
 * the cancellation of raw power sums, which loses everything for counts of 1e5 at the 4th power.
 *
 * Output, when the environment variable SSA_MOMENTS is set: one JSON member
 *   "mom":{"n":K,"mean":[..],"M2":[..],"M3":[..],"M4":[..]}
 * and, when SSA_MOMENT_BATCHES = B > 1, also "mom_b":[{..}, ..]: the same for B batches, trajectory
 * k going to batch k mod B. The supervisor reads them (ssafpga/moments.py) and uses the batches as
 * jackknife groups for standard errors, so they do not depend on how the work was chunked.
 * Accumulators are laid out batch-major: m[b * k + i].
 */
#ifndef SSA_MOMENTS_H
#define SSA_MOMENTS_H

#include <stdio.h>
#include <stdlib.h>

typedef struct { double n, mean, M2, M3, M4; } Mom;

static inline void mom_add(Mom *m, double x)
{
    double n1 = m->n, n = n1 + 1, d = x - m->mean, dn = d / n, dn2 = dn * dn, t1 = d * dn * n1;
    m->mean += dn;
    m->M4 += t1 * dn2 * (n * n - 3 * n + 3) + 6 * dn2 * m->M2 - 4 * dn * m->M3;
    m->M3 += t1 * dn * (n - 2) - 3 * dn * m->M2;
    m->M2 += t1;
    m->n = n;
}

/* a <- a merged with b */
static inline void mom_merge(Mom *a, const Mom *b)
{
    if (b->n == 0) return;
    if (a->n == 0) { *a = *b; return; }
    double na = a->n, nb = b->n, n = na + nb, d = b->mean - a->mean, d2 = d * d;
    double M2 = a->M2 + b->M2 + d2 * na * nb / n;
    double M3 = a->M3 + b->M3 + d2 * d * na * nb * (na - nb) / (n * n) + 3 * d * (na * b->M2 - nb * a->M2) / n;
    double M4 = a->M4 + b->M4 + d2 * d2 * na * nb * (na * na - na * nb + nb * nb) / (n * n * n)
              + 6 * d2 * (na * na * b->M2 + nb * nb * a->M2) / (n * n) + 4 * d * (na * b->M3 - nb * a->M3) / n;
    a->mean += d * nb / n; a->M2 = M2; a->M3 = M3; a->M4 = M4; a->n = n;
}

static inline Mom *mom_new(int k) { return (Mom *)calloc((size_t)(k > 0 ? k : 1), sizeof(Mom)); }

static inline void mom_merge_all(Mom *a, const Mom *b, int k)
{
    for (int i = 0; i < k; ++i) mom_merge(&a[i], &b[i]);
}

static inline int mom_wanted(void) { return getenv("SSA_MOMENTS") != NULL; }

static inline int mom_batches(void)
{
    const char *s = getenv("SSA_MOMENT_BATCHES");
    int b = s ? atoi(s) : 1;
    return b < 1 ? 1 : (b > 1024 ? 1024 : b);
}

/* prints ,"mom":{...} (with the leading comma) */
static inline void mom_print(FILE *f, const Mom *m, int k)
{
    fprintf(f, ",\"mom\":{\"n\":%.17g,\"mean\":[", k ? m[0].n : 0.0);
    for (int i = 0; i < k; ++i) fprintf(f, "%s%.17g", i ? "," : "", m[i].mean);
    fprintf(f, "],\"M2\":[");
    for (int i = 0; i < k; ++i) fprintf(f, "%s%.17g", i ? "," : "", m[i].M2);
    fprintf(f, "],\"M3\":[");
    for (int i = 0; i < k; ++i) fprintf(f, "%s%.17g", i ? "," : "", m[i].M3);
    fprintf(f, "],\"M4\":[");
    for (int i = 0; i < k; ++i) fprintf(f, "%s%.17g", i ? "," : "", m[i].M4);
    fprintf(f, "]}");
}

static inline void mom_print_one(FILE *f, const Mom *m, int k)
{
    fprintf(f, "{\"n\":%.17g,\"mean\":[", k ? m[0].n : 0.0);
    for (int i = 0; i < k; ++i) fprintf(f, "%s%.17g", i ? "," : "", m[i].mean);
    fprintf(f, "],\"M2\":[");
    for (int i = 0; i < k; ++i) fprintf(f, "%s%.17g", i ? "," : "", m[i].M2);
    fprintf(f, "],\"M3\":[");
    for (int i = 0; i < k; ++i) fprintf(f, "%s%.17g", i ? "," : "", m[i].M3);
    fprintf(f, "],\"M4\":[");
    for (int i = 0; i < k; ++i) fprintf(f, "%s%.17g", i ? "," : "", m[i].M4);
    fprintf(f, "]}");
}

/* m holds B batches of k values (batch-major); prints ,"mom":{merged} and, if B > 1, ,"mom_b":[..] */
static inline void mom_print_b(FILE *f, const Mom *m, int k, int B)
{
    Mom *all = mom_new(k);
    for (int b = 0; b < B; ++b) mom_merge_all(all, m + (size_t)b * k, k);
    fprintf(f, ",\"mom\":");
    mom_print_one(f, all, k);
    free(all);
    if (B > 1) {
        fprintf(f, ",\"mom_b\":[");
        for (int b = 0; b < B; ++b) { if (b) fprintf(f, ","); mom_print_one(f, m + (size_t)b * k, k); }
        fprintf(f, "]");
    }
}

#endif
