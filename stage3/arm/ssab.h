/* W7 job handler for the shared 10G mailbox server (ssajob.c).
 * The host sends the initial conditions, streams and static descriptors.
 * Keep dependencies and the shadow tree in PS DDR across each job.
 */
#include <string.h>

enum { P = 4096, N = 512, MAX_X = 0xffffff, SLOTS = 64, HEADER = 20 };
typedef uint32_t u32;
typedef uint64_t u64;
#ifdef SSA_W7_ARRAY
// A single server services independent lanes. Only initialization uses
// broadcast writes. The active lane owns the scratch space until resume.
#undef REG
#define PAGE(i) ((volatile u32 *)(0x40000000u + ((i) << 14)))
static volatile u32 *regs;
#define REG regs
#endif
static u64 tree[2*P];
static u32 high[N], first[N+1], edges[4*P], dirty[N], todo[N];
static u32 queued[P], nodes[P], nw, writes;
static const u32 *desc;

static void send(u32 reg, u32 index, u64 value) {
    REG[16] = (u32)value;
    REG[17] = value >> 32;
    REG[reg] = index;
}

static u32 field(const u32 *r, u32 bit, u32 width) {
    u32 v = r[bit/32] >> (bit%32);
    if (bit%32 + width > 32) v |= r[bit/32+1] << (32-bit%32);
    return v & ((1u << width)-1);
}

static void dependencies(u32 n, u32 m) {
    for (u32 i=0; i<=n; i++) first[i] = 0;
    // Count then fill the CSR rows backwards. Skip repeated factors.
    for (int pass=0; pass<2; pass++) {
        for (u32 j=0; j<m; j++) {
            const u32 *r = desc + 4*j;
            for (u32 a=0; a<4; a++) {
                u32 k = field(r,68+3*a,3);
                if (!pass && field(r,36+8*a,8) && field(r,9*a,9) >= n) fail(2,j);
                if (k > 4) fail(2,j);
                if (k == 4) continue;
                u32 i = field(r,9*k,9);
                if (i >= n) fail(2,j);
                // A pipelined repair cannot visit the same leaf twice
                // within a row. Validate the falling-factorial offsets.
                u32 repeated = 0;
                for (u32 b=0; b<a; b++) {
                    u32 prev = field(r,68+3*b,3);
                    if (prev < 4 && field(r,9*prev,9) == i) repeated++;
                }
                if (field(r,80+2*a,2) != repeated) fail(2,j);
                if (repeated) continue;
                if (pass) edges[--first[i]] = j;
                else first[i]++;
            }
        }
        if (!pass) for (u32 i=1; i<=n; i++) first[i] += first[i-1];
    }
}

// Exact 120-bit product and round-half-up, without __int128 on Cortex-A9.
static u64 upper(u32 j) {
    const u32 *r = desc + 4*j;
    int shift = (int8_t)field(r,112,8);
    u32 p[6] = {field(r,88,24)};
    if (!p[0]) return 0;
    for (u32 a=0; a<4; a++) {
        u32 k = field(r,68+3*a,3);
        if (k >= 4) continue;
        u32 x = high[field(r,9*k,9)], d = field(r,80+2*a,2);
        if (x <= d) return 0;
        u64 carry = 0;
        for (int b=0; b<4; b++) {
            carry += (u64)p[b]*(x-d);
            p[b] = carry;
            carry >>= 32;
        }
    }
    u64 low = (u64)p[0] | ((u64)p[1] << 32);
    if (shift >= 0) {
        if (shift >= 64 || p[2] || p[3] || low > (UINT64_MAX >> shift)) fail(3,j);
        return low << shift;
    }
    u32 s = -shift, b = s/32, rbit = s%32;
    u64 v = ((u64)p[b] | ((u64)p[b+1] << 32)) >> rbit;
    if (rbit) v |= (u64)p[b+2] << (64-rbit);
    if (s < 64 && (((u64)p[2] | ((u64)p[3] << 32)) >> s)) fail(3,j);
    v += (p[(s-1)/32] >> ((s-1)%32)) & 1;
    if (!v) fail(3,j);
    return v;
}

static void interval(u32 i, u32 mn, u32 mx) {
    u32 v = mx+(mx+9)/10;
    high[i] = v < MAX_X ? v : MAX_X;
    send(5,i,(mn-mn/10) | ((u64)high[i] << 24));
}

static void sum(u32 p) {
    u64 l = tree[2*p];
    tree[p] = l + tree[2*p+1];
    if (tree[p] < l) fail(4,p);
}

static void repair(u32 j) {
    u64 v = upper(j);
    if (v == tree[P+j]) return;
    tree[P+j] = v;
    send(7,j,v);
    writes++;
    for (u32 p=P+j; p>1; p>>=1) {
        sum(p/2);
        if (p & 1) continue; // Only the left child is stored in the PL.
        if (!queued[p/2]) {
            queued[p/2] = 1;
            nodes[nw++] = p/2;
        }
    }
}

static u64 pair(u32 i) {
    u32 lo = REG[i];
    return lo | ((u64)REG[i+1] << 32);
}

static void put64(u32 *p, u64 v) {
    p[0] = v;
    p[1] = v >> 32;
}

static void load_model(const u32 *x, u32 n, u32 m) {
    for (u32 i=0; i<n; i++) {
        if (x[i] > MAX_X) fail(2,i);
        interval(i,x[i],x[i]);
        REG[16] = x[i];
        for (u32 k=0; k<SLOTS; k++) REG[4] = (k<<9) | i;
    }
    for (u32 j=0; j<m; j++) {
        for (u32 i=0; i<4; i++) REG[16+i] = desc[4*j+i];
        REG[6] = j;
        tree[P+j] = upper(j);
        send(7,j,tree[P+j]);
    }
    for (u32 p=P-1; p; p--) {
        sum(p);
        send(8,p,tree[2*p]);
    }
}

typedef struct {
    u32 pauses, scans, updates;
    u64 scan_ticks, repair_ticks, flush_ticks;
} Service;

static inline void service_pause(Service *s, u32 n, u32 fpga_scan, u32 fpga_repair) {
    u32 st;
    s->pauses++;
    u64 mask = pair(5), done = fpga_scan ? 0 : pair(7);
    if (!mask) fail(8,s->pauses);
    u32 count = 0;
    while (mask) {
        u32 k = __builtin_ctzll(mask);
        mask &= mask-1;
        u64 record = REG[128+k];
        record |= (u64)REG[192+k]<<32;
        for (u32 b=0; b<4; b++, record>>=10) if (record & 512) {
            u32 i = record & 511;
            if (i >= n) fail(9,i);
            if (!dirty[i]) todo[count++] = i;
            dirty[i] = 1;
        }
    }
    for (u32 d=0; d<count; d++) {
        u32 i = todo[d], mn = MAX_X, mx = 0;
        dirty[i] = 0;
        u64 before = ticks();
        if (fpga_scan) {
            REG[10] = i;
            while (REG[1]&8) if (ticks()-before > 400000) fail(10,i);
            mn = REG[10];
            mx = REG[11];
        } else {
            REG[9] = i;
            for (u32 k=0; k<SLOTS; k++) if (!((done>>k)&1)) {
                u32 v = REG[64+k];
                if (v < mn) mn = v;
                if (v > mx) mx = v;
            }
        }
        s->scan_ticks += ticks()-before;
        if (mn > mx) fail(11,i);
        interval(i,mn,mx);
        s->scans++;
        u32 lo = first[i], hi = first[i+1];
        if (lo == hi) continue;
        before = ticks();
        if (fpga_repair) {
            REG[12] = lo | (hi<<15);
            do {
                st = REG[1];
                if (ticks()-before > 400000) fail(12,i);
            } while (st&16);
            if (st&4) fail(13,i);
        } else {
            for (u32 e=lo; e<hi; e++) repair(edges[e]);
        }
        s->repair_ticks += ticks()-before;
        s->updates += hi-lo;
    }
    if (!nw) return;
    u64 flush = ticks();
    for (u32 j=0; j<nw; j++) {
        u32 p = nodes[j];
        queued[p] = 0;
        send(8,p,tree[2*p]);
        writes++;
    }
    nw = 0;
    s->flush_ticks += ticks()-flush;
}

#ifdef SSA_W7_ARRAY
#include "ssab_array.h"
#else
static void run_program(const u32 *a, u32 words) {
    if (words < 262 || nsp || nval) fail(1,words);
    u32 n = a[0], m = a[1], fpga_scan = a[5] != 0, fpga_repair = a[5] == 2;
    if (!n || n>N || !m || m>P || words != 262+n+4*m || out_cap < HEADER+64*n ||
        a[5] > 2 || a[2] > 117 || !(a[3] | a[4])) fail(1,m);
    if (REG[0] != 0x55b30101 || (REG[1]&25)) fail(5,0);
    const u32 *x = a+262;
    // No processor reset between jobs, even after a rejected program.
    memset(tree,0,sizeof tree);
    memset(dirty,0,sizeof dirty);
    memset(queued,0,sizeof queued);
    nw = writes = 0;
    Service s = {0};
    desc = x+n;
    u64 begin = ticks();
    send(2,a[2],a[3] | ((u64)a[4]<<32));
    dependencies(n,m);
    if (fpga_repair) {
        for (u32 e=0; e<first[n]; e++) REG[13] = (edges[e]<<14) | e;
    }
    for (u32 k=0; k<SLOTS; k++) {
        for (u32 i=0; i<4; i++) REG[16+i] = a[6+4*k+i];
        REG[3] = k;
    }
    load_model(x,n,m);
    u64 run = ticks();
    for (;;) {
        // Only the initial launch loads a total in FPGA repair mode.
        if (fpga_repair && s.pauses) REG[14] = 0;
        else send(1,0,tree[1]);
        u32 st;
        do {
            st = REG[1];
            // Keep all three PL counters within 32 bits.
            if (ticks()-run > 8000000000ull) fail(6,s.pauses);
        } while (st&1);
        if (st&4) fail(7,s.pauses);
        if (st&2) break;
        service_pause(&s, n, fpga_scan, fpga_repair);
    }
    u64 end = ticks();
    out[0] = REG[2];
    out[1] = REG[3];
    out[2] = REG[4];
    out[3] = s.pauses;
    out[4] = s.scans;
    out[5] = s.updates;
    out[6] = writes;
    out[7] = first[n];
    for (u32 i=0; i<n; i++) {
        REG[9] = i;
        for (u32 k=0; k<SLOTS; k++) out[HEADER+k*n+i] = REG[64+k];
    }
    put64(out+8,run-begin);
    put64(out+10,end-run);
    put64(out+12,ticks()-end);
    put64(out+14,s.scan_ticks);
    put64(out+16,s.repair_ticks);
    put64(out+18,s.flush_ticks);
    nout = HEADER+64*n;
    events = out[2];
    records = SLOTS;
    drain_ticks = end-run;
}
#endif
