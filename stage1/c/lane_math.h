/* Shared Design A/B integer units and stream partitioning. */
#ifndef SSA_LANE_MATH_H
#define SSA_LANE_MATH_H

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

typedef unsigned __int128 u128;
typedef __int128 i128;

typedef struct {
    int xin, k, degree, D, F, G;
    i128 *c;              /* (2^k) x (degree+1) */
} SegPoly;

static void die(const char *m) { fprintf(stderr, "%s\n", m); exit(1); }

static i128 read_i128(FILE *f) {
    char buf[64];
    if (fscanf(f, "%63s", buf) != 1) die("read error");
    int neg = buf[0] == '-';
    i128 v = 0;
    for (char *p = buf + neg; *p; ++p) v = v * 10 + (*p - '0');
    return neg ? -v : v;
}
static int64_t read_i64(FILE *f) { return (int64_t)read_i128(f); }

static void read_segpoly(FILE *f, SegPoly *s, int64_t *ln2) {
    s->xin = (int)read_i64(f); s->k = (int)read_i64(f); s->degree = (int)read_i64(f);
    s->D = (int)read_i64(f); s->F = (int)read_i64(f); s->G = (int)read_i64(f);
    if (s->xin < 1 || s->xin > 63 || s->k < 0 || s->k > 16 || s->degree < 0 ||
        s->degree > 16 || s->D < 1 || s->D > s->xin - s->k || s->G < 0 || s->G > 126)
        die("invalid polynomial table");
    if (ln2) *ln2 = read_i64(f);
    size_t n = ((size_t)1 << s->k) * (s->degree + 1);
    s->c = malloc(n * sizeof(i128));
    if (!s->c) die("out of memory");
    for (size_t i = 0; i < n; ++i) s->c[i] = read_i128(f);
}

/* ---- xoroshiro128** ---------------------------------------------------------------------- */
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
typedef struct { uint64_t s0, s1; } Rng;
static inline uint64_t next64(Rng *r) {
    uint64_t s0 = r->s0, s1 = r->s1, out = rotl(s0 * 5, 7) * 9;
    s1 ^= s0;
    r->s0 = rotl(s0, 24) ^ s1 ^ (s1 << 16);
    r->s1 = rotl(s1, 37);
    return out;
}
static void jump(Rng *r) {
    static const uint64_t J[2] = {0xDF900294D8F554A5ULL, 0x170865DF4B3201FCULL};
    uint64_t a0 = 0, a1 = 0;
    for (int w = 0; w < 2; ++w)
        for (int b = 0; b < 64; ++b) {
            if ((J[w] >> b) & 1) { a0 ^= r->s0; a1 ^= r->s1; }
            next64(r);
        }
    r->s0 = a0; r->s1 = a1;
}
static uint64_t splitmix(uint64_t *x) {
    *x += 0x9E3779B97F4A7C15ULL;
    uint64_t z = *x;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static Rng seed_state(uint64_t seed) {
    Rng r; uint64_t x = seed;
    r.s0 = splitmix(&x); r.s1 = splitmix(&x);
    if (!r.s0 && !r.s1) r.s1 = 1;
    return r;
}

/* ---- arithmetic helpers (Python semantics) -------------------------------------------------- */
static inline int bitlen128(u128 v) {
    uint64_t hi = (uint64_t)(v >> 64), lo = (uint64_t)v;
    if (hi) return 128 - __builtin_clzll(hi);
    return lo ? 64 - __builtin_clzll(lo) : 0;
}
static inline u128 round_sig(u128 h, int bits) {    /* round half up to `bits` significant bits */
    if (bits <= 0) return h;
    int s = bitlen128(h) - bits;
    return s > 0 ? ((h + ((u128)1 << (s - 1))) >> s) << s : h;
}
static inline i128 rshift_round(i128 v, int s) {   /* s >= 1 */
    return (v + ((i128)1 << (s - 1))) >> s;
}
static inline i128 segpoly(const SegPoly *p, uint64_t X) {
    int s = (int)(X >> (p->xin - p->k));
    uint64_t t = (X >> (p->xin - p->k - p->D)) & (((uint64_t)1 << p->D) - 1);
    const i128 *c = p->c + (size_t)s * (p->degree + 1);
    i128 acc = c[p->degree];
    for (int i = p->degree - 1; i >= 0; --i) acc = c[i] + rshift_round(acc * (i128)t, p->D);
    return p->G > 0 ? rshift_round(acc, p->G) : acc;
}
static inline i128 neglog(const SegPoly *unit, int64_t ln2, uint64_t U) {
    if (U >= ((uint64_t)1 << 53)) return 0;
    int n = 64 - __builtin_clzll(U);
    int z1 = 53 - n + 1;
    uint64_t X = (U << z1) - ((uint64_t)1 << 53);
    return (i128)z1 * ln2 - segpoly(unit, X);
}
static inline i128 recip(const SegPoly *unit, uint64_t A, int *n) {
    *n = 64 - __builtin_clzll(A);
    uint64_t Xn = A << (64 - *n);
    uint64_t X = Xn - ((uint64_t)1 << 63);
    return segpoly(unit, X);
}

#endif
