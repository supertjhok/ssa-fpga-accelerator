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
    c->err_code = code; c->err_pc = pc; c->out_words = nout; c->status = ST_ERROR;
    Xil_DCacheFlush();
    for (;;) {}
}

static void put(uint32_t w, uint32_t pc)
{
    if (nout >= c->out_cap) fail(2, pc);
    out[nout++] = w;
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
        } else {
            fail(5, pc);
        }
    }
    c->out_words = nout;
    c->status = ST_DONE;
    Xil_DCacheFlush();
    for (;;) {}
}
