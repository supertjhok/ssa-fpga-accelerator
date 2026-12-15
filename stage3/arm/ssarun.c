/* Bare-metal runner for the SSA lane array (ARM core 0, image ssa_zc706).
 *
 * The PC (stage3/run_board.py) writes a control block at CTRL_ADDR and a bus program (stage2/host.py,
 * binary-encoded) into PS DDR over JTAG, starts this program, and waits for status DONE. Between
 * start and DONE the PC does nothing: the ARM loads the models and slots, runs the lanes, drains
 * their record FIFOs and stops them, writing everything it reads to an output buffer.
 *
 * Program words (one operation each, as stage2/tb/tb_top.sv replays them in simulation):
 *   1 a d        write register a (word address) <- d
 *   2 a          read register a                      -> output 0x52 a d
 *   3 a m v      poll: read a until (d & m) == v
 *   4 n          wait n PL cycles (200 MHz)
 *   5            mark                                 -> output 0x4D lo hi (global timer, 400 MHz)
 *   6 mask nw    drain: until every lane in mask is done and its FIFO empty, take each head record
 *                (nw words)                           -> output 0x51 lane w0 .. w(nw-1)
 *   7 mask nw    DMA drain, copy: consume the record DMA ring (DMA_BASE, DMA_LOG2 as set by the
 *                program) until every lane in mask is done and DMA_ST.idle and all is read
 *                                                     -> output 0x51 lane w0 .. w(nw-1) per record
 *   8 mask nw    DMA drain, hash: the same, but each record only updates its lane's hash sum and
 *                its slot's count                     -> output per lane in mask, at the end:
 *                                                        0x48 lane sum_lo sum_hi count[0..63]
 *                record hash (stage3/run_board.py rec_hash): h = sum_i (w_i ^ i*0x85EBCA6B) *
 *                ((0x9E3779B1 + i*0x7F4A7C16) | 1) over the 32-bit words (64-bit products and sum),
 *                then h ^= h >> 29; h *= 0xBF58476D1CE4E5B9; h ^= h >> 32; lane sum += h.
 * Registers: stage2/rtl/ssa_regs.sv, at 0x4000_0000 (M_AXI_GP0).
 */
#include <stdint.h>
#include "xil_cache.h"
#include "xparameters.h"
#include "xil_mmu.h"

#define CTRL_ADDR   0x01F00000u
#define REG         ((volatile uint32_t *)0x40000000u)
#define GT          ((volatile uint32_t *)0xF8F00200u)
#define SSARUN_MAGIC 0x55A0C0DEu
#define ST_RUNNING  1u
#define ST_DONE     0x600Du
#define ST_ERROR    0xE0u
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
/* the ring is mapped inner write-back, outer non-cacheable: the L2 never holds it, so new data
 * needs only an L1 invalidate by address (DCIMVAC) */
#define RING_ATTR   0x14DE6u
#define PF          32u                  /* ring prefetch distance, beats (256 B; 1 KB gains nothing) */
#define TIMEOUT_S   1200.0

typedef struct {
    uint32_t magic;                       /* in */
    uint32_t prog_addr, prog_words;       /* in: program */
    uint32_t out_addr, out_cap;           /* in: output buffer (words) */
    volatile uint32_t status;             /* out */
    uint32_t out_words, err_code, err_pc; /* out */
    uint32_t records, polls_max;          /* out */
    uint32_t wait_addr, wait_value;       /* in: before the program, wait for *wait_addr == wait_value */
    uint32_t pad[3];
} ctrl_t;

static ctrl_t *c;
static uint32_t *out;
static uint32_t nout;

static uint64_t ticks(void)
{
    uint32_t hi, lo, hi2;
    do { hi = GT[1]; lo = GT[0]; hi2 = GT[1]; } while (hi != hi2);
    return ((uint64_t)hi << 32) | lo;
}

static void fail(uint32_t code, uint32_t pc)
{
    __asm__ volatile("" ::: "memory");      /* output words before the status */
    c->err_code = code; c->err_pc = pc; c->out_words = nout; c->status = ST_ERROR;
    Xil_DCacheFlush();
    for (;;) {}
}

static void put(uint32_t w, uint32_t pc)
{
    if (nout >= c->out_cap) fail(2, pc);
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

static uint32_t cnt[16][64];
static uint64_t hsum[16];

/* Consume the DMA ring until every lane in mask is done, the DMA is idle and all is read.
 * hash = 0: copy records to the output; 1: fold them into hsum/cnt. */
static void dma_drain(uint32_t mask, uint32_t nw, int hash, uint32_t pc)
{
    const uint32_t base = REG[A_DMA_BASE], lg = REG[A_DMA_LOG2];
    const uint32_t rb = 1u << (lg - 3), nb = (nw + 1) / 2;   /* ring beats, beats per record */
    const uint64_t *ring = (const uint64_t *)base;
    static uint32_t mapped_base, mapped_lg;
    if (mapped_base != base || mapped_lg != lg) {
        for (uint32_t a = base; a < base + (rb << 3); a += 0x100000u) Xil_SetTlbAttributes(a, RING_ATTR);
        mapped_base = base; mapped_lg = lg;
    }
    for (int l = 0; l < 16; ++l) { hsum[l] = 0; for (int k = 0; k < 64; ++k) cnt[l][k] = 0; }
    uint32_t rdp = REG[A_DMA_RD];
    uint32_t w[64];
    const uint64_t tmax = (uint64_t)(TIMEOUT_S * (XPAR_CPU_CORE_CLOCK_FREQ_HZ / 2.0));
    uint64_t t0 = ticks();
    for (;;) {
        uint32_t dm = REG[A_DONE], st = REG[A_DMA_ST], wr = REG[A_DMA_WR];
        int fin = (dm & mask) == mask && (st & 1u);
        if (wr - rdp >= nb) {
            uint32_t a = rdp & (rb - 1), n = wr - rdp;           /* new beats, maybe wrapping */
            if (a + n <= rb) l1_invalidate(base + a * 8, base + (a + n) * 8);
            else { l1_invalidate(base + a * 8, base + rb * 8); l1_invalidate(base, base + (a + n - rb) * 8); }
            while (wr - rdp >= nb) {
                /* each ring line is a cold miss (outer non-cacheable: no L2): prefetch PF beats ahead */
                for (uint32_t q = PF; q < PF + nb; q += 4)
                    if (wr - rdp > q) __builtin_prefetch(&ring[(rdp + q) & (rb - 1)]);
                for (uint32_t b = 0; b < nb; ++b) {
                    uint64_t v = ring[(rdp + b) & (rb - 1)];
                    w[2 * b] = (uint32_t)v; w[2 * b + 1] = (uint32_t)(v >> 32);
                }
                uint32_t lane = (w[0] >> 12) & 15u;
                if (hash) {
                    hsum[lane] += rec_hash(w, nw);
                    cnt[lane][w[0] & 63u]++;
                } else {
                    put(0x51, pc); put(lane, pc);
                    for (uint32_t i = 0; i < nw; ++i) put(w[i], pc);
                }
                c->records++;
                rdp += nb;
            }
            REG[A_DMA_RD] = rdp;
            t0 = ticks();
        } else if (fin && rdp == wr) break;
        else if (ticks() - t0 > tmax) fail(6, pc);
    }
    if (hash)
        for (uint32_t l = 0; l < 16; ++l) {
            if (!(mask >> l & 1)) continue;
            put(0x48, pc); put(l, pc); put((uint32_t)hsum[l], pc); put((uint32_t)(hsum[l] >> 32), pc);
            for (int k = 0; k < 64; ++k) put(cnt[l][k], pc);
        }
}

int main(void)
{
    GT[2] |= 1u;                          /* start the global timer: this BSP leaves it stopped */
    c = (ctrl_t *)CTRL_ADDR;
    Xil_DCacheInvalidateRange((INTPTR)c, sizeof *c);
    if (c->magic != SSARUN_MAGIC) { c->status = ST_ERROR; c->err_code = 1; Xil_DCacheFlush(); for (;;) {} }
    const uint32_t *prog = (const uint32_t *)c->prog_addr;
    Xil_DCacheInvalidateRange((INTPTR)prog, c->prog_words * 4);
    if (c->wait_addr) {
        /* The power monitor on core 1: its boot code (xil-crt0) zeroes the shared global timer,
         * so nothing timed may start before it runs. Its status word is in a section it maps
         * non-cacheable; map it so here too, then wait for "logging". */
        Xil_SetTlbAttributes(c->wait_addr & ~0xFFFFFu, NORM_NONCACHE);
        while (*(volatile uint32_t *)c->wait_addr != c->wait_value) {}
    }
    out = (uint32_t *)c->out_addr;
    nout = 0;
    c->records = 0;
    c->status = ST_RUNNING;
    const uint64_t tmax = (uint64_t)(TIMEOUT_S * (XPAR_CPU_CORE_CLOCK_FREQ_HZ / 2.0));
    uint32_t pc = 0;
    while (pc < c->prog_words) {
        uint32_t op = prog[pc];
        if (op == 1) {
            REG[prog[pc + 1]] = prog[pc + 2];
            pc += 3;
        } else if (op == 2) {
            uint32_t a = prog[pc + 1];
            uint32_t d = REG[a];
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
                    while (n != 0) {           /* every record in place now, then the next lane */
                        put(0x51, pc); put(l, pc);
                        for (uint32_t w = 0; w < nw; ++w) put(REG[A_REC + w], pc);
                        REG[A_REC_POP] = l;
                        c->records++;
                        got = 1;
                        n = REG[A_REC_CNT];    /* 0 while the next head is being fetched */
                    }
                }
                if (fin && !got) break;
                if (ticks() - t0 > tmax) fail(4, pc);
            }
            pc += 3;
        } else if (op == 7 || op == 8) {
            dma_drain(prog[pc + 1], prog[pc + 2], op == 8, pc);
            pc += 3;
        } else {
            fail(5, pc);
        }
    }
    c->out_words = nout;
    __asm__ volatile("" ::: "memory");      /* output words before the status */
    c->status = ST_DONE;
    Xil_DCacheFlush();
    for (;;) {}
}
