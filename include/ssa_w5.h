/* ARM actions at a timeline-mode pause (docs/board_tier1.md §2-3), shared by the ARM job server
 * (stage3/arm/ssajob.c) and the lane's C copy (stage1/c/lane_a.c). The specification is
 * stage1/ssa_model/arm_w5.py; this file follows it line for line.
 *
 * A window's actions are one flat program of 32-bit words:
 *   nact, then per action
 *     0 n s_1 .. s_n                              divide: x_s <- Binomial(x_s, 1/2) by popcount
 *     1 n t_1 .. t_n (len (op lo hi)*len)*n       assign: evaluate every code, then x_t <- round
 *   (op, arg) with arg a double split into its low and high 32 bits; opcodes as arm_w5.OPS.
 */
#ifndef SSA_W5_H
#define SSA_W5_H
#include <stdint.h>
#include <string.h>
#include <math.h>

typedef struct { uint64_t s0, s1; } W5Rng;

static inline uint64_t w5_rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t w5_next(W5Rng *r) {
    uint64_t s0 = r->s0, s1 = r->s1, out = w5_rotl(s0 * 5, 7) * 9;
    s1 ^= s0;
    r->s0 = w5_rotl(s0, 24) ^ s1 ^ (s1 << 16);
    r->s1 = w5_rotl(s1, 37);
    return out;
}
static inline uint64_t w5_splitmix(uint64_t *x) {
    *x += 0x9E3779B97F4A7C15ULL;
    uint64_t z = *x;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
/* the division stream of the slot whose main stream has global index `index` */
static inline W5Rng w5_dstream(uint64_t dseed, uint64_t index) {
    uint64_t x = dseed ^ ((index + 1) * 0x9E3779B97F4A7C15ULL);
    W5Rng r;
    r.s0 = w5_splitmix(&x);
    r.s1 = w5_splitmix(&x);
    if (!r.s0 && !r.s1) r.s1 = 1;
    return r;
}

static inline int64_t w5_binomial_half(int64_t n, W5Rng *ds) {
    int64_t m = 0;
    for (; n >= 64; n -= 64) m += __builtin_popcountll(w5_next(ds));
    if (n > 0) m += __builtin_popcountll(w5_next(ds) & ((1ULL << n) - 1));
    return m;
}

static inline double w5_arg(const uint32_t *p) {
    uint64_t b = (uint64_t)p[0] | ((uint64_t)p[1] << 32);
    double v;
    memcpy(&v, &b, sizeof v);
    return v;
}

#define W5_STACK 64
#define W5_MAX_SP 16
/* Grid observable program: count, then one length and that many op/lo/hi
 * triples per observable. Check once before consuming any packed records. */
static inline int w5_obs_valid(const uint32_t *p, uint32_t words, uint32_t nsp) {
    if (!words || !p[0]) return 0;
    uint32_t at = 1;
    for (uint32_t i = 0; i < p[0]; ++i) {
        if (at >= words) return 0;
        uint32_t len = p[at++], depth = 0;
        if (len > (words - at) / 3) return 0;
        for (uint32_t j = 0; j < len; ++j, at += 3) {
            uint32_t op = p[at], take = 1;
            double arg = w5_arg(p + at + 1);
            if (op > 19 || !isfinite(arg)) return 0;
            if (op <= 1) {
                if (op == 1 && (arg < 0 || arg >= nsp || arg != floor(arg))) return 0;
                take = 0;
            } else if (op <= 5 || (op >= 10 && op <= 15)) take = 2;
            else if (op == 16 || op == 17 || op == 19) {
                if (arg < 1 || arg > W5_STACK || arg != floor(arg)) return 0;
                take = op == 19 ? 2 * (uint32_t)arg + 1 : (uint32_t)arg;
            }
            if (depth < take || depth - take >= W5_STACK) return 0;
            depth = depth - take + 1;
        }
        if (depth != 1) return 0;
    }
    return at == words;
}

/* evaluates one code of `len` ops at p (3 words each); returns its value */
static inline double w5_eval(const uint32_t *p, int len, const int64_t *x) {
    double st[W5_STACK];
    int sp = 0;
    for (int i = 0; i < len; ++i, p += 3) {
        uint32_t op = p[0];
        double arg = w5_arg(p + 1);
        if (op == 0) st[sp++] = arg;
        else if (op == 1) st[sp++] = (double)x[(int)arg];
        else if ((op >= 2 && op <= 5) || (op >= 10 && op <= 15)) {
            double b = st[--sp], a = st[--sp], v = 0;
            switch (op) {
                case 2: v = a + b; break;
                case 3: v = a - b; break;
                case 4: v = a * b; break;
                case 5: v = a / b; break;
                case 10: v = a < b; break;
                case 11: v = a <= b; break;
                case 12: v = a > b; break;
                case 13: v = a >= b; break;
                case 14: v = a == b; break;
                default: v = a != b; break;
            }
            st[sp++] = v;
        }
        else if (op == 6) st[sp - 1] = -st[sp - 1];
        else if (op == 7) st[sp - 1] = fabs(st[sp - 1]);
        else if (op == 8) st[sp - 1] = floor(st[sp - 1]);
        else if (op == 9) st[sp - 1] = ceil(st[sp - 1]);
        else if (op == 16 || op == 17) {
            int k = (int)arg, all = 1, any = 0;
            for (int q = sp - k; q < sp; ++q) { if (st[q] != 0) any = 1; else all = 0; }
            sp -= k;
            st[sp++] = op == 16 ? all : any;
        }
        else if (op == 18) st[sp - 1] = st[sp - 1] == 0;
        else if (op == 19) {
            int k = (int)arg, b = sp - (2 * k + 1);
            double out = st[sp - 1];
            for (int q = 0; q < k; ++q) if (st[b + 2 * q + 1] != 0) { out = st[b + 2 * q]; break; }
            sp = b;
            st[sp++] = out;
        }
    }
    return st[0];
}

/* ARM moment buffer, one grid time in one batch. Raw species precede
 * observables, which must see the joint counts of this particular trajectory.
 * The caller passes a validated program or NULL for a counts-only job. */
static inline int w5_fold_record_compensated(double *m, const uint32_t *w, uint32_t nsp, uint32_t cb,
                                             const uint32_t *obs, double *residual) {
    int64_t counts[W5_MAX_SP];
    if (obs && nsp > W5_MAX_SP) return 0;
    const double n = m[0] + 1.0, inv = 1.0 / n;
    const uint32_t mask = cb >= 32 ? 0xFFFFFFFFu : (1u << cb) - 1u;
    const uint32_t width = nsp + (obs ? *obs++ : 0);
    for (uint32_t i = 0; i < width; ++i, m += 5) {
        double x;
        if (i < nsp) {
            const uint32_t bit = i * cb, k = 1 + bit / 32, s = bit % 32;
            uint64_t win = w[k] | ((uint64_t)w[k + 1] << 32);
            uint32_t v = (uint32_t)(win >> s) & mask;
            if (obs) counts[i] = v;
            x = (double)v;
        } else {
            uint32_t len = *obs++;
            x = w5_eval(obs, (int)len, counts);
            if (!isfinite(x)) return 0;
            obs += 3 * len;
        }
        /* Retain the part of the mean increment lost to rounding. For
         * nearly constant, large counts it affects the next M3 update. */
        const double low = residual ? residual[i] : 0.;
        const double d = (x - m[1]) - low, dn = d * inv, dn2 = dn * dn, t1 = d * dn * (n - 1.0);
        m[4] += t1 * dn2 * (n * n - 3.0 * n + 3.0) + 6.0 * dn2 * m[2] - 4.0 * dn * m[3];
        m[3] += t1 * dn * (n - 2.0) - 3.0 * dn * m[2];
        m[2] += t1;
        const double step = dn + low, mean = m[1] + step;
        if (residual) residual[i] = (m[1] - mean) + step;
        m[1] = mean;
        m[0] = n;
        if (i >= nsp && (!isfinite(m[4]) || !isfinite(m[3]) || !isfinite(m[2]))) return 0;
    }
    return 1;
}

static inline int w5_fold_record(double *m, const uint32_t *w, uint32_t nsp, uint32_t cb,
                                 const uint32_t *obs) {
    return w5_fold_record_compensated(m, w, nsp, cb, obs, NULL);
}

static inline int64_t w5_to_count(double v, int64_t cmax) {
    if (v != v) return 0;
    double q = floor(v + 0.5);
    if (q <= 0) return 0;
    if (q >= (double)cmax) return cmax;
    return (int64_t)q;
}

#define W5_MAXASSIGN 64
/* applies a window's action program (p: nact first) to the counts x; returns the words used */
static inline int w5_apply(const uint32_t *p, int64_t *x, W5Rng *ds, int64_t cmax) {
    const uint32_t *p0 = p;
    uint32_t nact = *p++;
    for (uint32_t a = 0; a < nact; ++a) {
        uint32_t kind = *p++, n = *p++;
        if (kind == 0) {
            for (uint32_t i = 0; i < n; ++i) { int s = (int)p[i]; x[s] = w5_binomial_half(x[s], ds); }
            p += n;
        } else {
            const uint32_t *tg = p;
            double v[W5_MAXASSIGN];
            p += n;
            for (uint32_t i = 0; i < n; ++i) {
                int len = (int)*p++;
                v[i] = w5_eval(p, len, x);
                p += 3 * len;
            }
            for (uint32_t i = 0; i < n; ++i) x[tg[i]] = w5_to_count(v[i], cmax);
        }
    }
    return (int)(p - p0);
}
#endif
