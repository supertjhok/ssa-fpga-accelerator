/* W7 shared-bound rejection SSA, one group of up to 64 trajectories.
 * See stage1/ssa_model/lane_b.py for the compiler and linear-scan oracle.
 * issue_cycles models port contention and slot reuse, excluding slow-path service.
 */
#include <inttypes.h>
#include <string.h>
#include "lane_math.h"

// Budget per slot: 24 selector stages, 25 rate stages, 15 remaining
// for address generation, counts, acceptance and writeback. No forwarding.
enum { CMAX = (1 << 24) - 1, LATENCY = 64, KMAX = 64 };
typedef struct {
    uint32_t C;
    int shift, nf, nd, addresses;
    int s[4], dec[4], dest[4], delta[4];
    uint64_t lower;
} Reaction;

static int M, N, K, P = 1, ft, frac, sparse_bounds;
static uint64_t end, *tree, *tally, *selected;
static uint32_t *x, *lo, *hi;
static Reaction *rx;
static int *start, *edges;
static SegPoly ln1p, inv1p;
static int64_t ln2;
static uint64_t events, candidates, quick, exits, updates, stalls, slow_reads, writes, lookups;
static uint64_t barriers, scans;
static int pilot;
static int phase_shift;
static uint8_t *classes;
static uint32_t knots[4][256][2];
static uint64_t *evaluated, *patched, zero_products, zero_patches;

static void *array(size_t size, size_t length) {
    void *p = calloc(length, size);
    if (!p) die("out of memory");
    return p;
}

static int field(FILE *f, int min, int max) {
    i128 v = read_i128(f);
    if (v < min || v > max) die("invalid lane B field");
    return (int)v;
}

static inline uint64_t propensity(const Reaction *r, const uint32_t *counts) {
    u128 value = r->C;
    for (int a = 0; a < r->nf; a++) {
        int v = (int)counts[r->s[a]] - r->dec[a];
        if (v <= 0) return 0;
        value *= (unsigned)v;
    }
    if (!value) return 0;
    if (r->shift >= 0) {
        if (value > (UINT64_MAX >> r->shift)) die("propensity overflow");
        return (uint64_t)value << r->shift;
    }
    value = rshift_round((i128)value, -r->shift);
    if (!value || value > UINT64_MAX) die("propensity out of range");
    return (uint64_t)value;
}

static void update(int j) {
    Reaction *r = &rx[j];
    r->lower = propensity(r, lo);
    int p = P+j;
    uint64_t mass = propensity(r, hi);
    if (evaluated) {
        evaluated[j]++;
        zero_products += mass == 0;
        zero_patches += mass == 0 && tree[p] != 0;
        patched[j] += mass != tree[p];
    }
    tree[p] = mass;
    while ((p >>= 1)) {
        uint64_t left = tree[2*p], right = tree[2*p+1];
        if (left > UINT64_MAX - right) die("bound sum overflow");
        tree[p] = left + right;
    }
}

static void bounds(int i, uint32_t a, uint32_t b) {
    lo[i] = a - a/10;
    uint32_t v = sparse_bounds && b < 8 ? b : b + (b+9)/10;
    hi[i] = v < CMAX ? v : CMAX;
}

static void load(const char *path) {
    FILE *f = fopen(path, "r");
    char tag[16];
    if (!f || fscanf(f, "%15s", tag) != 1 || strcmp(tag, "LANE_B"))
        die("expected LANE_B input");
    int version = field(f, 1, 4);
    M = field(f, 1, 65536); N = field(f, 1, 65536);
    frac = field(f, 0, 56); ft = field(f, 1, 61);
    end = read_i64(f);
    if (!end || end > INT64_MAX) die("invalid horizon");
    read_segpoly(f, &ln1p, &ln2);
    read_segpoly(f, &inv1p, NULL);
    if (ln1p.F != 40 || inv1p.F != 34 || ln1p.xin != 53 || inv1p.xin != 63)
        die("invalid time units");
    while (P < M) P *= 2;
    tree = array(sizeof(*tree), 2*P);
    tally = array(sizeof(*tally), M);
    selected = array(sizeof(*selected), M);
    rx = array(sizeof(*rx), M);
    x = array(sizeof(*x), K*N);
    lo = array(sizeof(*lo), N); hi = array(sizeof(*hi), N);
    start = array(sizeof(int), N+1);
    edges = array(sizeof(int), 4*M);
    for (int k = 0; k < K; k++) {
        if (k && (version & 1)) memcpy(x+k*N, x, N*sizeof(*x));
        else for (int i = 0; i < N; i++) x[k*N+i] = field(f, 0, CMAX);
    }
    for (int i = 0; i < N; i++) {
        uint32_t a = x[i], b = a;
        for (int k = 1; k < K; k++) {
            uint32_t v = x[k*N+i];
            if (v < a) a = v;
            if (v > b) b = v;
        }
        bounds(i, a, b);
    }
    for (int j = 0; j < M; j++) {
        Reaction *r = &rx[j];
        r->C = field(f, 0, CMAX); r->shift = field(f, -120, 63);
        r->nf = field(f, 0, 4); r->nd = field(f, 0, 4);
        for (int a = 0; a < r->nf; a++) {
            int s = r->s[a] = field(f, 0, N-1);
            int dec = r->dec[a] = field(f, 0, 3);
            int first = !a || s != r->s[a-1];
            if ((a && s < r->s[a-1]) || dec != (first ? 0 : r->dec[a-1]+1))
                die("invalid falling factorial");
            if (first) { start[s+1]++; r->addresses++; }
        }
        for (int a = 0; a < r->nd; a++) {
            int s = r->dest[a] = field(f, 0, N-1);
            if (a && s <= r->dest[a-1]) die("unsorted destination");
            r->delta[a] = field(f, -128, 127);
            int hit = 0;
            for (int b = 0; b < r->nf; b++) hit |= r->s[b] == s;
            r->addresses += !hit;
        }
        if (r->addresses > 4) die("too many distinct counts");
        update(j);
    }
    if (version >= 3) {
        phase_shift = field(f, 0, 36);
        int groups = field(f, 1, 3);
        classes = array(sizeof(*classes), M);
        for (int j = 0; j < M; j++) classes[j] = field(f, 0, groups);
        for (int i = 1; i <= groups; i++) for (int k = 0; k < 256; k++) {
            knots[i][k][0] = (uint32_t)read_i64(f);
            knots[i][k][1] = (uint32_t)read_i64(f);
        }
    }
    fclose(f);
    // Sparse species -> dependent reactions, with each repeated reactant listed once.
    for (int i = 0; i < N; i++) start[i+1] += start[i];
    int *next = array(sizeof(int), N);
    memcpy(next, start, N*sizeof(int));
    for (int j = 0; j < M; j++)
        for (int a = 0; a < rx[j].nf; a++)
            if (!rx[j].dec[a]) edges[next[rx[j].s[a]]++] = j;
    free(next);
}

static inline uint64_t wait_ticks(uint64_t random, uint64_t total) {
    int n;
    i128 L = neglog(&ln1p, ln2, (random >> 11)+1);
    i128 R = recip(&inv1p, total, &n);
    int shift = ft + frac - ln1p.F - inv1p.F - (n-1);
    u128 p = round_sig(L, 24) * round_sig(R, 24);
    if (shift >= 0) return p > (UINT64_MAX >> shift) ? UINT64_MAX : (uint64_t)p << shift;
    // A very slow source can still exceed the entire 64-bit clock after
    // a right shift. Saturate before narrowing so the wait never wraps.
    if (shift <= -127) return 0;
    p = rshift_round((i128)p, -shift);
    return p > UINT64_MAX ? UINT64_MAX : (uint64_t)p;
}

// The integrated lane allows the other K-1 positions to retire before
// refreshing bounds, then resumes at the first slot that left an interval.
static void simulate(Rng base, int banks, int trace, int deferred) {
    int restart = -1, dirty[4*KMAX], ndirty = 0;
    unsigned char *marked = array(1, N);
    // Attribute each coalesced species repair to its first triggering
    // reaction. This avoids generating a per-candidate trace for partition studies.
    uint64_t *origins = deferred ? array(sizeof(uint64_t), 4*M) : NULL;
    uint64_t t[KMAX] = {0}, ready[KMAX] = {0}, free_at[8] = {0}, cycle = 0, blocked = 0;
    Rng streams[KMAX];
    for (int k = 0; k < K; k++) { streams[k] = base; jump(&base); }
    int live = K;
    uint64_t round_no = 0, last_issue = 0;
    printf("{\"trace\":[");
    while (live) {
        for (int k = 0; k < K; k++) {
            // Only the planning subprocess can stop mid-trajectory. Bound
            // rejected proposals and repair traffic as well as acceptances.
            if (pilot && (events >= 524288 || candidates >= 2097152 || updates >= 1048576))
                goto done;
            if (k == restart) {
                barriers++;
                scans += ndirty;
                for (int d = 0; d < ndirty; d++) {
                    int s = dirty[d];
                    marked[s] = 0;
                    uint32_t mn = CMAX, mx = 0;
                    for (int h = 0; h < K; h++) if (t[h] < end) {
                        uint32_t y = x[h*N+s];
                        if (y < mn) mn = y;
                        if (y > mx) mx = y;
                        slow_reads++;
                    }
                    uint32_t old_hi = hi[s], old_lo = lo[s];
                    bounds(s, mn, mx);
                    if (sparse_bounds && old_hi == hi[s]) {
                        // PL acceptance always tests the actual rate. Maintain
                        // the C-only early acceptance shortcut independently.
                        if (old_lo != lo[s])
                            for (int q = start[s]; q < start[s+1]; q++)
                                rx[edges[q]].lower = propensity(&rx[edges[q]], lo);
                        continue;
                    }
                    for (int q = start[s]; q < start[s+1]; q++) { update(edges[q]); updates++; }
                }
                ndirty = 0;
                restart = -1;
            }
            if (t[k] == end) continue;
            last_issue = 80*round_no + k;
            uint64_t total = tree[1];
            Rng *g = &streams[k];
            uint64_t dt = total ? wait_ticks(next64(g), total) : UINT64_MAX;
            if (cycle < ready[k]) cycle = ready[k];
            if (dt >= end - t[k]) {
                t[k] = end; live--; cycle++;
                continue;
            }
            t[k] += dt;
            stalls += dt == 0;
            uint64_t target = ((u128)next64(g)*total) >> 64;
            int node = 1;
            while (node < P) {
                node *= 2;
                if (target >= tree[node]) { target -= tree[node]; node++; }
            }
            int j = node-P;
            Reaction *r = &rx[j];
            // Bank by slot. Read each distinct address once. A second port
            // writes the corresponding accepted changes at a fixed offset.
            int bank = k % banks;
            if (cycle < free_at[bank]) {
                blocked += free_at[bank] - cycle;
                cycle = free_at[bank];
            }
            free_at[bank] = cycle + r->addresses;
            ready[k] = cycle + LATENCY;
            cycle++;
            lookups += r->addresses;
            uint32_t *row = x+k*N;
            u128 draw = (u128)next64(g)*tree[node];
            uint64_t test = draw >> 64;
            if (classes && classes[j]) {
                uint64_t phase = t[k] >> phase_shift;
                if (phase >= (1u<<28)) die("invalid thinning timestamp");
                uint32_t *pair = knots[classes[j]][phase>>20];
                int64_t slope = (int32_t)pair[1];
                uint64_t weight = pair[0]+((slope*(int64_t)(phase&0xfffff))>>20);
                u128 adjusted = ((draw >> 48)*weight) >> 43;
                test = adjusted > UINT64_MAX ? UINT64_MAX : (uint64_t)adjusted;
            }
            int accept = test < r->lower;
            quick += accept;
            if (!accept) accept = test < propensity(r, row);
            if (trace) printf("%s[%d,%" PRIu64 ",%d,%d]", candidates ? "," : "", k, t[k], j, accept);
            candidates++;
            selected[j]++;
            if (!accept) continue;
            events++; tally[j]++; writes += r->nd;
            uint64_t previous_exits = exits;
            for (int a = 0; a < r->nd; a++) {
                int s = r->dest[a], v = (int)row[s]+r->delta[a];
                if (v < 0 || v > CMAX) die("count overflow");
                row[s] = v;
                if (row[s] >= lo[s] && row[s] <= hi[s] && !(sparse_bounds && !v)) continue;
                exits++;
                if (deferred) {
                    if (restart < 0) restart = k;
                    if (!marked[s]) {
                        dirty[ndirty++] = s;
                        origins[4*j+a]++;
                    }
                    marked[s] = 1;
                    continue;
                }
                uint32_t mn = v, mx = v;
                for (int h = 0; h < K; h++) if (t[h] < end) {
                    uint32_t y = x[h*N+s];
                    if (y < mn) mn = y;
                    if (y > mx) mx = y;
                    slow_reads++;
                }
                bounds(s, mn, mx);
                for (int q = start[s]; q < start[s+1]; q++) { update(edges[q]); updates++; }
            }
            barriers += !deferred && exits != previous_exits;
        }
        round_no++;
    }
done:
    if (pilot) {
        printf("],\"pilot\":1,\"events\":%" PRIu64 ",\"candidates\":%" PRIu64
               ",\"updates\":%" PRIu64 ",\"scans\":%" PRIu64 ",\"barriers\":%" PRIu64 "}\n",
               events, candidates, updates, scans, barriers);
        return;
    }
    printf("],\"events\":%" PRIu64 ",\"candidates\":%" PRIu64 ",\"quick\":%" PRIu64
           ",\"exits\":%" PRIu64 ",\"updates\":%" PRIu64 ",\"zero_ticks\":%" PRIu64
           ",\"slow_reads\":%" PRIu64 ",\"count_reads\":%" PRIu64 ",\"writes\":%" PRIu64
           ",\"bank_stalls\":%" PRIu64 ",\"issue_cycles\":%" PRIu64 ",\"latency\":%d",
           events,candidates,quick,exits,updates,stalls,slow_reads,lookups,writes,blocked,cycle,LATENCY);
    // Integrated RTL: 31 clocks to mark the last terminal proposal,
    // one stop clock and 80 drain clocks at every stop including the last.
    if (deferred && K == 64 && banks == 4)
        printf(",\"pl_cycles\":%" PRIu64, last_issue + 31 + 81*(barriers+1));
    printf(",\"update_barriers\":%" PRIu64 ",\"firings\":[", barriers);
    for (int j = 0; j < M; j++) printf("%s%" PRIu64, j?",":"", tally[j]);
    if (deferred) {
        printf("],\"selected\":[");
        for (int j = 0; j < M; j++) printf("%s%" PRIu64, j?",":"", selected[j]);
        printf("],\"repair_origins\":[");
        int comma = 0;
        for (int j = 0; j < M; j++) for (int a = 0; a < rx[j].nd; a++) {
            uint64_t v = origins[4*j+a];
            if (v) printf("%s[%d,%d,%" PRIu64 "]", comma++ ? "," : "", j, rx[j].dest[a], v);
        }
        free(origins);
        if (evaluated) {
            printf("],\"zero_products\":%" PRIu64 ",\"zero_patches\":%" PRIu64
                   ",\"evaluated\":[", zero_products, zero_patches);
            for (int j = 0; j < M; j++) printf("%s%" PRIu64, j?",":"", evaluated[j]);
            printf("],\"patched\":[");
            for (int j = 0; j < M; j++) printf("%s%" PRIu64, j?",":"", patched[j]);
        }
    }
    printf("],\"final\":[");
    for (int k = 0; k < K; k++) {
        printf("%s[", k?",":"");
        for (int i = 0; i < N; i++) printf("%s%u", i?",":"",x[k*N+i]);
        printf("]");
    }
    puts("]}");
}

int main(int argc, char **argv) {
    int profile = argc >= 8 && !strcmp(argv[argc-1], "repairs");
    if (profile) argc--;
    if (argc == 8 && (!strcmp(argv[7], "pilot") || !strcmp(argv[7], "pilot_sparse"))) {
        pilot = 1;
        sparse_bounds = !strcmp(argv[7], "pilot_sparse");
        argc--;
    }
    if ((argc == 8 || argc == 10) && !strcmp(argv[argc-1], "sparse")) {
        sparse_bounds = 1;
        argc--;
    }
    if (argc != 6 && argc != 7 && argc != 9)
        die("usage: lane_b MODEL SLOTS SEED BANKS TRACE [DEFERRED [S0 S1] [sparse] [repairs]]");
    K = atoi(argv[2]);
    int banks = atoi(argv[4]);
    if (K < 1 || K > KMAX || !(banks == 1 || banks == 2 || banks == 4 || banks == 8))
        die("invalid slot or bank count");
    load(argv[1]);
    // Exclude initialization. Audit the changing selector masses only.
    if (profile) {
        if (pilot || argc < 7 || !atoi(argv[6])) die("repairs requires a deferred run");
        evaluated = array(sizeof(*evaluated), M);
        patched = array(sizeof(*patched), M);
    }
    Rng base = seed_state(strtoull(argv[3], NULL, 10));
    if (argc == 9) {
        base.s0 = strtoull(argv[7], NULL, 10);
        base.s1 = strtoull(argv[8], NULL, 10);
        if (!(base.s0 | base.s1)) die("invalid stream state");
    }
    simulate(base, banks, atoi(argv[5]), argc >= 7 && atoi(argv[6]));
    free(evaluated);
    free(patched);
    return 0;
}
