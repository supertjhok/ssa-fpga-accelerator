/* Job server for the 10G images (ARM core 0, images ssa_zc706_net_top).
 *
 * The PC talks to the board over 10G Ethernet (UDP) through a 256 KiB mailbox in the PL
 * (stage3/rtl/ssa_net_mbox.sv), which this program sees at 0x4004_0000. It is loaded once over JTAG
 * and then serves jobs until the board is reset: the PC writes a bus program (the same program as
 * stage3/ssarun.c's, stage2/host.py) and a job header into the mailbox, then a new sequence number;
 * this program copies the program to PS DDR, runs it, and writes back its output words and, for a
 * moment drain, the moments of every species, then the sequence number as done.
 *
 * Mailbox (byte offsets; 32-bit words unless noted):
 *   0x0000  cmd_magic JOB_MAGIC, cmd_seq             written by the PC, seq last
 *   0x0008  done_seq, status (ST_*)                   written here, done_seq last
 *   0x0010  boot (BOOT_MAGIC once up), heartbeat, version, records (progress)
 *   0x0020  job: prog_words, nsp (species with moments), cb (bits per count), batches,
 *                out_cap (words), reserved[3]
 *   0x0100  result: out_words, records, err_code, err_pc, flagged, events_lo, events_hi, run_lo,
 *                   run_hi (global-timer ticks, 400 MHz, of the moment drain), job ticks lo, hi
 *   0x1000  moments: doubles [batch][species][5] = n, mean, M2, M3, M4 (central sums)
 *   0x6000  output words (as ssarun's), up to out_cap
 *   0x10000 the program (up to 48 Ki words)
 *
 * Program words: those of ssarun.c (ops 1-8), plus
 *   9 mask nw   DMA drain, moments: as op 7, but each record only adds its species counts
 *               (nsp of them, cb bits each, from word 1 on) to batch (record index mod batches),
 *               by Pebay's online update; records whose neg/overflow flags are set are counted in
 *               'flagged' (and still added)    -> output per lane in mask, at the end:
 *                                                 0x43 lane count[0..63] (records per slot)
 */
#include <stdint.h>
#include <setjmp.h>
#include "xil_cache.h"
#include "xparameters.h"
#include "xil_mmu.h"

#define REG         ((volatile uint32_t *)0x40000000u)
#define MB          ((volatile uint32_t *)0x40040000u)
#define GT          ((volatile uint32_t *)0xF8F00200u)
#define PROG_ADDR   0x02000000u
#define OUT_ADDR    0x08000000u
#define JOB_MAGIC   0x4A4F4231u          /* "JOB1" */
#define BOOT_MAGIC  0x55A0B007u
#define VERSION     1u
#define ST_IDLE     0u
#define ST_RUNNING  1u
#define ST_DONE     0x600Du
#define ST_ERROR    0xE0u
/* mailbox word indices */
#define W_CMD_MAGIC 0
#define W_CMD_SEQ   1
#define W_DONE_SEQ  2
#define W_STATUS    3
#define W_BOOT      4
#define W_HEART     5
#define W_VERSION   6
#define W_PROGRESS  7
#define W_JOB       8
#define W_RES       64
#define W_MOM       (0x1000 / 4)
#define W_OUT       (0x6000 / 4)
#define W_PROG      (0x10000 / 4)
#define MOM_MAX_W   ((0x6000 - 0x1000) / 4)
#define OUT_MAX_W   ((0x10000 - 0x6000) / 4)
#define PROG_MAX_W  ((0x40000 - 0x10000) / 4)

#define A_DONE      0x005u
#define A_RDSEL     0x048u
#define A_REC_POP   0x049u
#define A_REC_CNT   0x069u
#define A_REC       0x070u
#define A_DMA_BASE  0x00Bu
#define A_DMA_LOG2  0x00Cu
#define A_DMA_RD    0x00Du
#define A_DMA_WR    0x00Eu
#define A_DMA_ST    0x00Fu
#define RING_ATTR   0x14DE6u             /* inner write-back, outer non-cacheable (see ssarun.c) */
#define PF          32u
#define TIMEOUT_S   1200.0
#define MAX_SP      16
#define MAX_B       64

static jmp_buf job_env;
static uint32_t *out, nout, out_cap, records, flagged, err_code, err_pc;
static uint64_t events, drain_ticks;
static uint32_t nsp, cb, nbatch;
static double mom[MAX_B][MAX_SP][5];

static uint64_t ticks(void)
{
    uint32_t hi, lo, hi2;
    do { hi = GT[1]; lo = GT[0]; hi2 = GT[1]; } while (hi != hi2);
    return ((uint64_t)hi << 32) | lo;
}

static void fail(uint32_t code, uint32_t pc)
{
    err_code = code; err_pc = pc;
    longjmp(job_env, 1);
}

static void put(uint32_t w, uint32_t pc)
{
    if (nout >= out_cap) fail(2, pc);
    out[nout++] = w;
}

static uint64_t rec_hash(const uint32_t *w, uint32_t nw)
{
    uint64_t h = 0;
    for (uint32_t i = 0; i < nw; ++i)
        h += (uint64_t)(w[i] ^ (i * 0x85EBCA6Bu)) * ((0x9E3779B1u + i * 0x7F4A7C16u) | 1u);
    h ^= h >> 29;
    h *= 0xBF58476D1CE4E5B9ull;
    h ^= h >> 32;
    return h;
}

static void l1_invalidate(uintptr_t a, uintptr_t e)
{
    for (a &= ~(uintptr_t)31; a < e; a += 32)
        __asm__ volatile("mcr p15, 0, %0, c7, c6, 1" :: "r"(a) : "memory");
    __asm__ volatile("dsb" ::: "memory");
}

/* one record into its batch: counts are nsp fields of cb bits from word 1 (stage2/host.py pack) */
static void add_moments(const uint32_t *w, uint32_t nw)
{
    double *m0 = &mom[records % nbatch][0][0];
    const double n = m0[0] + 1.0, inv = 1.0 / n;
    const uint32_t mask = cb >= 32 ? 0xFFFFFFFFu : (1u << cb) - 1u;
    for (uint32_t i = 0; i < nsp; ++i) {
        const uint32_t bit = i * cb, k = 1 + bit / 32, s = bit % 32;
        uint64_t win = w[k] | ((uint64_t)w[k + 1] << 32);
        const double x = (double)((uint32_t)(win >> s) & mask);
        double *m = m0 + 5 * i;
        const double d = x - m[1], dn = d * inv, dn2 = dn * dn, t1 = d * dn * (n - 1.0);
        m[4] += t1 * dn2 * (n * n - 3.0 * n + 3.0) + 6.0 * dn2 * m[2] - 4.0 * dn * m[3];
        m[3] += t1 * dn * (n - 2.0) - 3.0 * dn * m[2];
        m[2] += t1;
        m[1] += dn;
        m[0] = n;
    }
    /* status words follow the counts and the time: events in bits 0..39, neg/overflow in 104..135 */
    const uint32_t *st = w + nw - 6;
    events += st[0] | ((uint64_t)(st[1] & 0xFFu) << 32);
    if ((st[3] >> 8) | (st[4] & 0xFFu)) flagged++;
}

/* Consume the DMA ring until every lane in mask is done, the DMA is idle and all is read.
 * mode 0: copy records to the output; 1: hash them; 2: moments. */
static uint32_t cnt[16][64];
static uint64_t hsum[16];

static void dma_drain(uint32_t mask, uint32_t nw, int mode, uint32_t pc)
{
    const uint32_t base = REG[A_DMA_BASE], lg = REG[A_DMA_LOG2];
    const uint32_t rb = 1u << (lg - 3), nb = (nw + 1) / 2;
    const uint64_t *ring = (const uint64_t *)base;
    static uint32_t mapped_base, mapped_lg;
    if (nw > 64 || (mode == 2 && 1 + (nsp * cb + 31) / 32 + 1 > nw)) fail(7, pc);
    if (mapped_base != base || mapped_lg != lg) {
        for (uint32_t a = base; a < base + (rb << 3); a += 0x100000u) Xil_SetTlbAttributes(a, RING_ATTR);
        mapped_base = base; mapped_lg = lg;
    }
    for (int l = 0; l < 16; ++l) { hsum[l] = 0; for (int k = 0; k < 64; ++k) cnt[l][k] = 0; }
    uint32_t rdp = REG[A_DMA_RD];
    uint32_t w[66];
    const uint64_t tmax = (uint64_t)(TIMEOUT_S * (XPAR_CPU_CORE_CLOCK_FREQ_HZ / 2.0));
    const uint64_t tstart = ticks();
    uint64_t t0 = tstart;
    for (;;) {
        uint32_t dm = REG[A_DONE], st = REG[A_DMA_ST], wr = REG[A_DMA_WR];
        int fin = (dm & mask) == mask && (st & 1u);
        if (wr - rdp >= nb) {
            uint32_t a = rdp & (rb - 1), n = wr - rdp;
            if (a + n <= rb) l1_invalidate(base + a * 8, base + (a + n) * 8);
            else { l1_invalidate(base + a * 8, base + rb * 8); l1_invalidate(base, base + (a + n - rb) * 8); }
            while (wr - rdp >= nb) {
                for (uint32_t q = PF; q < PF + nb; q += 4)
                    if (wr - rdp > q) __builtin_prefetch(&ring[(rdp + q) & (rb - 1)]);
                for (uint32_t b = 0; b < nb; ++b) {
                    uint64_t v = ring[(rdp + b) & (rb - 1)];
                    w[2 * b] = (uint32_t)v; w[2 * b + 1] = (uint32_t)(v >> 32);
                }
                uint32_t lane = (w[0] >> 12) & 15u;
                if (mode == 2) {
                    add_moments(w, nw);
                    cnt[lane][w[0] & 63u]++;
                } else if (mode == 1) {
                    hsum[lane] += rec_hash(w, nw);
                    cnt[lane][w[0] & 63u]++;
                } else {
                    put(0x51, pc); put(lane, pc);
                    for (uint32_t i = 0; i < nw; ++i) put(w[i], pc);
                }
                records++;
                rdp += nb;
            }
            REG[A_DMA_RD] = rdp;
            MB[W_PROGRESS] = records;
            t0 = ticks();
        } else if (fin && rdp == wr) break;
        else if (ticks() - t0 > tmax) fail(6, pc);
    }
    drain_ticks += ticks() - tstart;
    if (mode == 1)
        for (uint32_t l = 0; l < 16; ++l) {
            if (!(mask >> l & 1)) continue;
            put(0x48, pc); put(l, pc); put((uint32_t)hsum[l], pc); put((uint32_t)(hsum[l] >> 32), pc);
            for (int k = 0; k < 64; ++k) put(cnt[l][k], pc);
        }
    if (mode == 2)                       /* records per slot: with them the PC can rebuild the exact set */
        for (uint32_t l = 0; l < 16; ++l) {
            if (!(mask >> l & 1)) continue;
            put(0x43, pc); put(l, pc);
            for (int k = 0; k < 64; ++k) put(cnt[l][k], pc);
        }
}

static void run_program(const uint32_t *prog, uint32_t prog_words)
{
    const uint64_t tmax = (uint64_t)(TIMEOUT_S * (XPAR_CPU_CORE_CLOCK_FREQ_HZ / 2.0));
    uint32_t pc = 0;
    while (pc < prog_words) {
        uint32_t op = prog[pc];
        if (op == 1) {
            REG[prog[pc + 1]] = prog[pc + 2];
            pc += 3;
        } else if (op == 2) {
            uint32_t a = prog[pc + 1], d = REG[a];
            put(0x52, pc); put(a, pc); put(d, pc);
            pc += 2;
        } else if (op == 3) {
            uint32_t a = prog[pc + 1], m = prog[pc + 2], v = prog[pc + 3];
            uint64_t t0 = ticks();
            while ((REG[a] & m) != v)
                if (ticks() - t0 > tmax) fail(3, pc);
            pc += 4;
        } else if (op == 4) {
            uint64_t t0 = ticks(), n = 2ull * prog[pc + 1];
            while (ticks() - t0 < n) {}
            pc += 2;
        } else if (op == 5) {
            uint64_t t = ticks();
            put(0x4D, pc); put((uint32_t)t, pc); put((uint32_t)(t >> 32), pc);
            pc += 1;
        } else if (op == 6) {
            uint32_t mask = prog[pc + 1], nw = prog[pc + 2];
            uint64_t t0 = ticks();
            for (;;) {
                uint32_t dm = REG[A_DONE], fin = 1, got = 0;
                for (uint32_t l = 0; l < 16; ++l) {
                    if (!(mask >> l & 1)) continue;
                    REG[A_RDSEL] = l << 8;
                    uint32_t n = REG[A_REC_CNT];
                    if (n == 0) { if (!(dm >> l & 1)) fin = 0; continue; }
                    while (n != 0) {
                        put(0x51, pc); put(l, pc);
                        for (uint32_t w = 0; w < nw; ++w) put(REG[A_REC + w], pc);
                        REG[A_REC_POP] = l;
                        records++;
                        got = 1;
                        n = REG[A_REC_CNT];
                    }
                }
                if (fin && !got) break;
                if (ticks() - t0 > tmax) fail(4, pc);
            }
            pc += 3;
        } else if (op == 7 || op == 8 || op == 9) {
            dma_drain(prog[pc + 1], prog[pc + 2], op - 7, pc);
            pc += 3;
        } else {
            fail(5, pc);
        }
    }
}

static void mb_put64(uint32_t w, uint64_t v) { MB[w] = (uint32_t)v; MB[w + 1] = (uint32_t)(v >> 32); }

int main(void)
{
    GT[2] |= 1u;                          /* the BSP leaves the global timer stopped */
    out = (uint32_t *)OUT_ADDR;
    uint32_t *prog = (uint32_t *)PROG_ADDR;
    MB[W_STATUS] = ST_IDLE;
    MB[W_DONE_SEQ] = MB[W_CMD_SEQ];       /* a command left from before this boot is not run */
    MB[W_VERSION] = VERSION;
    MB[W_PROGRESS] = 0;
    __asm__ volatile("dsb" ::: "memory");
    MB[W_BOOT] = BOOT_MAGIC;
    volatile uint32_t done = MB[W_DONE_SEQ], heart = 0;
    for (;;) {
        uint32_t seq = MB[W_CMD_SEQ];
        if (seq == done || MB[W_CMD_MAGIC] != JOB_MAGIC) { MB[W_HEART] = ++heart; continue; }
        const uint64_t tj = ticks();
        MB[W_STATUS] = ST_RUNNING;
        uint32_t pw = MB[W_JOB + 0];
        nsp = MB[W_JOB + 1]; cb = MB[W_JOB + 2]; nbatch = MB[W_JOB + 3]; out_cap = MB[W_JOB + 4];
        nout = 0; records = 0; flagged = 0; events = 0; drain_ticks = 0; err_code = 0; err_pc = 0;
        MB[W_PROGRESS] = 0;
        volatile uint32_t status = ST_DONE;
        if (pw > PROG_MAX_W || nsp > MAX_SP || nbatch == 0 || nbatch > MAX_B || cb == 0 || cb > 32
            || nsp * nbatch * 10 > MOM_MAX_W) {
            status = ST_ERROR; err_code = 8;
        } else {
            if (out_cap == 0 || out_cap > OUT_MAX_W) out_cap = OUT_MAX_W;
            for (uint32_t i = 0; i < pw; ++i) prog[i] = MB[W_PROG + i];
            for (uint32_t b = 0; b < nbatch; ++b)
                for (uint32_t i = 0; i < nsp; ++i)
                    for (int k = 0; k < 5; ++k) mom[b][i][k] = 0.0;
            if (setjmp(job_env) == 0) run_program(prog, pw);
            else status = ST_ERROR;
        }
        /* results, then the moments and output words, then status and done (last) */
        for (uint32_t i = 0; i < nout; ++i) MB[W_OUT + i] = out[i];
        if (status == ST_DONE)
            for (uint32_t b = 0; b < nbatch; ++b)
                for (uint32_t i = 0; i < nsp; ++i)
                    for (int k = 0; k < 5; ++k) {
                        union { double d; uint64_t u; } v = { .d = mom[b][i][k] };
                        mb_put64(W_MOM + 2 * ((b * nsp + i) * 5 + k), v.u);
                    }
        MB[W_RES + 0] = nout; MB[W_RES + 1] = records; MB[W_RES + 2] = err_code; MB[W_RES + 3] = err_pc;
        MB[W_RES + 4] = flagged;
        mb_put64(W_RES + 5, events);
        mb_put64(W_RES + 7, drain_ticks);
        mb_put64(W_RES + 9, ticks() - tj);
        MB[W_STATUS] = status;
        __asm__ volatile("dsb" ::: "memory");
        MB[W_DONE_SEQ] = seq;
        done = seq;
    }
}
