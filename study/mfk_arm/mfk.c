/* mfk.c: mass fluctuation kinetics (full covariance) and its LNA self-check, for one network compiled in
 * from mfk_model.h (made by study/mfk_arm/gen_model.py). Same source on the host and on the ZC706's A9.
 * See study/README.md and study/mfk.py (the reference implementation this one is checked against).
 *
 * State: mu[N], C[N*N] (kept symmetric), ev (expected events: d ev/dt = sum_j E[a_j]).
 * Integrator: Dormand-Prince 5(4), adaptive, error norm max_i |err_i| / (ATOL + RTOL |y_i|).
 * Modes: 0 = MFK (E[a_j] includes the covariance terms), 1 = LNA (mass-action mean, E[a_j] = a_j(mu)).
 *
 * Host build:  gcc -O2 -o mfk.exe mfk.c -lm   (prints results and time)
 * ARM build:   -DMFK_ARM, standalone BSP; writes the result block at RES (see below) for xsdb to read.
 */
#include <math.h>
#include <stdint.h>
#include <string.h>
#include "mfk_model.h"
#ifndef MAXFEV
#define MAXFEV 2000000   /* past this, report failure: the solve is stiff or the closure is failing */
#endif   /* M, N, T_END, X0[N], KIND[M], RA[M], RB[M], CR[M], NNET[M], NS[M][3], ND[M][3] */

#define NY (N + N * N + 1)
static double Y[NY], K1[NY], K2[NY], K3[NY], K4[NY], K5[NY], K6[NY], K7[NY], YT[NY], Y5[NY];
static double EA[M], JC[N * N];
static long NFEV;
static int MODE;

static void rhs(const double *y, double *f) {
    const double *mu = y, *C = y + N;
    double *dmu = f, *dC = f + N;
    NFEV++;
    memset(f, 0, sizeof(double) * NY);
    memset(JC, 0, sizeof JC);
    double a0 = 0;
    for (int j = 0; j < M; ++j) {
        int a = RA[j], b = RB[j];
        double e, g1 = 0, g2 = 0;   /* propensity and its gradient (d/dx_a, d/dx_b) at mu */
        switch (KIND[j]) {
        case 0: e = CR[j]; break;
        case 1: e = CR[j] * mu[a]; g1 = CR[j]; break;
        case 2: e = CR[j] * mu[a] * mu[b]; g1 = CR[j] * mu[b]; g2 = CR[j] * mu[a];
                if (!MODE) { e += CR[j] * C[a * N + b]; }
                break;
        default: e = CR[j] * mu[a] * (mu[a] - 1) * 0.5; g1 = CR[j] * (mu[a] - 0.5);
                 if (!MODE) { e += CR[j] * C[a * N + a] * 0.5; }
                 break;
        }
        EA[j] = e; a0 += e;
        for (int q = 0; q < NNET[j]; ++q) {
            int s = NS[j][q]; double d = ND[j][q];
            dmu[s] += d * e;
            for (int q2 = 0; q2 < NNET[j]; ++q2) dC[s * N + NS[j][q2]] += d * ND[j][q2] * e;   /* noise */
            /* J C row s += d * (grad a_j)^T C */
            if (g1 != 0) { const double *Cr = C + a * N; double *J = JC + s * N; double w = d * g1; for (int k = 0; k < N; ++k) J[k] += w * Cr[k]; }
            if (g2 != 0) { const double *Cr = C + b * N; double *J = JC + s * N; double w = d * g2; for (int k = 0; k < N; ++k) J[k] += w * Cr[k]; }
        }
    }
    for (int i = 0; i < N; ++i)
        for (int k = 0; k < N; ++k) dC[i * N + k] += JC[i * N + k] + JC[k * N + i];
    f[NY - 1] = a0;
}

/* Dormand-Prince 5(4) coefficients */
static const double c2 = 1. / 5, c3 = 3. / 10, c4 = 4. / 5, c5 = 8. / 9;
static const double a21 = 1. / 5, a31 = 3. / 40, a32 = 9. / 40, a41 = 44. / 45, a42 = -56. / 15, a43 = 32. / 9,
    a51 = 19372. / 6561, a52 = -25360. / 2187, a53 = 64448. / 6561, a54 = -212. / 729,
    a61 = 9017. / 3168, a62 = -355. / 33, a63 = 46732. / 5247, a64 = 49. / 176, a65 = -5103. / 18656,
    b1 = 35. / 384, b3 = 500. / 1113, b4 = 125. / 192, b5 = -2187. / 6784, b6 = 11. / 84,
    e1 = 71. / 57600, e3 = -71. / 16695, e4 = 71. / 1920, e5 = -17253. / 339200, e6 = 22. / 525, e7 = -1. / 40;

typedef struct { long nfev, steps, rejects; int ok; } Res;

static Res solve(int mode, double rtol, double atol) {
    Res r = {0, 0, 0, 1};
    MODE = mode; NFEV = 0;
    memset(Y, 0, sizeof Y);
    for (int i = 0; i < N; ++i) Y[i] = X0[i];
    double t = 0, h = T_END * 1e-6;
    (void)c2; (void)c3; (void)c4; (void)c5;
    rhs(Y, K1);
    while (t < T_END) {
        if (t + h > T_END) h = T_END - t;
        int n = NY;
        for (int i = 0; i < n; ++i) YT[i] = Y[i] + h * a21 * K1[i];
        rhs(YT, K2);
        for (int i = 0; i < n; ++i) YT[i] = Y[i] + h * (a31 * K1[i] + a32 * K2[i]);
        rhs(YT, K3);
        for (int i = 0; i < n; ++i) YT[i] = Y[i] + h * (a41 * K1[i] + a42 * K2[i] + a43 * K3[i]);
        rhs(YT, K4);
        for (int i = 0; i < n; ++i) YT[i] = Y[i] + h * (a51 * K1[i] + a52 * K2[i] + a53 * K3[i] + a54 * K4[i]);
        rhs(YT, K5);
        for (int i = 0; i < n; ++i) YT[i] = Y[i] + h * (a61 * K1[i] + a62 * K2[i] + a63 * K3[i] + a64 * K4[i] + a65 * K5[i]);
        rhs(YT, K6);
        for (int i = 0; i < n; ++i) Y5[i] = Y[i] + h * (b1 * K1[i] + b3 * K3[i] + b4 * K4[i] + b5 * K5[i] + b6 * K6[i]);
        rhs(Y5, K7);
        double err = 0;
        for (int i = 0; i < n - 1; ++i) {   /* the event integral is not error-controlled */
            double e = h * (e1 * K1[i] + e3 * K3[i] + e4 * K4[i] + e5 * K5[i] + e6 * K6[i] + e7 * K7[i]);
            double sc = atol + rtol * fmax(fabs(Y[i]), fabs(Y5[i]));
            double q = fabs(e) / sc;
            if (q > err) err = q;
        }
        if (err <= 1) {
            t += h; memcpy(Y, Y5, sizeof Y); memcpy(K1, K7, sizeof K1); r.steps++;   /* FSAL */
        } else r.rejects++;
        double fac = err > 0 ? 0.9 * pow(err, -0.2) : 5;
        if (fac > 5) fac = 5;
        if (fac < 0.2) fac = 0.2;
        h *= fac;
        if (h < T_END * 1e-14 || NFEV > MAXFEV) { r.ok = 0; break; }
    }
    r.nfev = NFEV;
    return r;
}

/* Result block: [0] status (1 running, 2 done), [1] N, [2..] per mode: nfev, steps, rejects, ok, cycles_lo,
   cycles_hi (global timer, 400 MHz on the board), then doubles: events, mean[N], var[N]. */
#ifdef MFK_ARM
#define RES ((volatile uint32_t *)0x01E00000u)
#define GT ((volatile uint32_t *)0xF8F00200u)
static uint64_t now(void) { uint32_t hi, lo; do { hi = GT[1]; lo = GT[0]; } while (hi != GT[1]); return ((uint64_t)hi << 32) | lo; }
#include "xil_cache.h"
int main(void) {
    GT[2] |= 1u;
    RES[0] = 1; RES[1] = N;
    volatile uint32_t *p = RES + 2;
    for (int mode = 0; mode < 2; ++mode) {
        uint64_t t0 = now();
        Res r = solve(mode, RTOL, ATOL);
        uint64_t dt = now() - t0;
        p[0] = r.nfev; p[1] = r.steps; p[2] = r.rejects; p[3] = r.ok; p[4] = (uint32_t)dt; p[5] = (uint32_t)(dt >> 32);
        volatile double *d = (volatile double *)(p + 6);
        d[0] = Y[NY - 1];
        for (int i = 0; i < N; ++i) { d[1 + i] = Y[i]; d[1 + N + i] = Y[N + i * N + i]; }
        p += 6 + 2 * (1 + 2 * N);
    }
    Xil_DCacheFlush();
    RES[0] = 2;
    Xil_DCacheFlush();
    for (;;) {}
}
#else
#include <stdio.h>
#include <time.h>
int main(void) {
    for (int mode = 0; mode < 2; ++mode) {
        int reps = 0; Res r; clock_t t0 = clock(), t1;
        do { r = solve(mode, RTOL, ATOL); reps++; t1 = clock(); } while ((double)(t1 - t0) / CLOCKS_PER_SEC < 0.5);
        double us = 1e6 * (double)(t1 - t0) / CLOCKS_PER_SEC / reps;
        printf("{\"mode\":\"%s\",\"N\":%d,\"M\":%d,\"ok\":%d,\"nfev\":%ld,\"steps\":%ld,\"rejects\":%ld,\"host_us\":%.1f,\"events\":%.8g,\"mean\":[",
               mode ? "lna" : "mfk", N, M, r.ok, r.nfev, r.steps, r.rejects, us, Y[NY - 1]);
        for (int i = 0; i < N; ++i) printf("%s%.8g", i ? "," : "", Y[i]);
        printf("],\"var\":[");
        for (int i = 0; i < N; ++i) printf("%s%.8g", i ? "," : "", Y[N + i * N + i]);
        printf("]}\n");
    }
    return 0;
}
#endif
