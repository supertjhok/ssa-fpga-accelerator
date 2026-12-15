/* ZC706 board power monitor on ARM core 1 (AMP, USE_AMP=1 BSP), alongside the SSA runner on core 0.
 * Adapted from FDFD_PE boards/zc706/arm/pwrmon/pwrmon.c: the same UCD90120A (U48, PMBus 0x65) reads
 * through PS I2C0 and the PCA9548 switch (U65 @ 0x74, channel 7). Changes: control block and ring at
 * 0x0F000000 / 0x0F100000, mapped non-cacheable in this core's MMU so JTAG and the other core see
 * them in DDR without cache maintenance (core 1 must not run L2 operations while core 0 uses the
 * shared L2); the global timer is started if stopped. Records are timestamped with the global
 * timer, which ssarun.c's marks also use, so run_board.py can cut the power log at the marks.
 *
 *   1. Scan: for each page 0..11, VOUT_MODE (0x20), READ_VOUT (0x8B), READ_IOUT (0x8C).
 *   2. Log: for the pages in ctrl->pages, READ_VOUT and READ_IOUT every period_us into the ring.
 *   3. Stops when ctrl->cmd becomes 0 (written over JTAG), status 2989.
 * Bus writes: PCA9548 channel select and the UCD PAGE register only.
 */
#include <stdint.h>
#include <string.h>
#include "xil_cache.h"
#include "xparameters.h"
#include "xiicps.h"
#include "xil_mmu.h"

#define CTRL_ADDR   0x0F000000u
#define RING_ADDR   0x0F100000u
#define RING_N      131072u          /* records (64 B each: 8 MiB) */
#define MUX_ADDR    0x74
#define UCD_ADDR    0x65
#define NPAGE       12
#define PWRMON_MAGIC 0xA5A5B0B0u

typedef struct {
    uint32_t magic, cmd, npages, period_us;          /* in (cmd 1 = run; 0 written to stop) */
    uint8_t  pages[NPAGE]; uint32_t pad0;            /* in: pages to log, in order */
    volatile uint32_t status, err, seq, sweeps_failed; /* out */
    uint32_t scan_mode[NPAGE], scan_vout[NPAGE], scan_iout[NPAGE], scan_st[NPAGE];
    uint64_t t_start;                                /* global timer (CPU/2) at the first record */
    uint32_t timer_hz, ring_n, ring_addr, pad1;
} ctrl_t;

typedef struct {
    uint64_t t;                                      /* global timer */
    uint32_t seq, bad;                               /* bad: bit p set if page p failed */
    uint16_t vout[NPAGE], iout[NPAGE];               /* raw PMBus words */
} rec_t;                                             /* 64 bytes */

#define GT ((volatile uint32_t *)0xF8F00200u)
static uint64_t ticks(void)
{
    uint32_t hi, lo, hi2;
    do { hi = GT[1]; lo = GT[0]; hi2 = GT[1]; } while (hi != hi2);
    return ((uint64_t)hi << 32) | lo;
}

static XIicPs iic;

static int wait_idle(void)
{
    for (int i = 0; i < 1000000; ++i)
        if (!XIicPs_BusIsBusy(&iic)) return 0;
    return -1;
}

static int send(uint8_t addr, uint8_t *b, int n)
{
    if (wait_idle()) return -1;
    return XIicPs_MasterSendPolled(&iic, b, n, addr) == XST_SUCCESS ? 0 : -2;
}

/* Command byte, repeated start, read n bytes. */
static int read_cmd(uint8_t cmd, uint8_t *out, int n)
{
    if (wait_idle()) return -1;
    XIicPs_SetOptions(&iic, XIICPS_REP_START_OPTION);
    int r = XIicPs_MasterSendPolled(&iic, &cmd, 1, UCD_ADDR);
    XIicPs_ClearOptions(&iic, XIICPS_REP_START_OPTION);
    if (r != XST_SUCCESS) return -3;
    r = XIicPs_MasterRecvPolled(&iic, out, n, UCD_ADDR);
    return r == XST_SUCCESS ? 0 : -4;
}

static int set_page(uint8_t p)
{
    uint8_t b[2] = {0x00, p};
    return send(UCD_ADDR, b, 2);
}

static int read_word(uint8_t cmd, uint16_t *w)
{
    uint8_t b[2] = {0, 0};
    int r = read_cmd(cmd, b, 2);
    *w = (uint16_t)(b[0] | (b[1] << 8));
    return r;
}

int main(void)
{
    for (UINTPTR a = CTRL_ADDR; a < RING_ADDR + RING_N * 64u; a += 0x100000u)
        Xil_SetTlbAttributes(a, NORM_NONCACHE);           /* 1 MiB sections */
    GT[2] |= 1u;
    ctrl_t *c = (ctrl_t *)CTRL_ADDR;
    if (c->magic != PWRMON_MAGIC) { c->status = 0xE0; c->err = 1; for (;;) {} }
    c->timer_hz = XPAR_CPU_CORE_CLOCK_FREQ_HZ / 2;
    c->ring_n = RING_N; c->ring_addr = RING_ADDR;
    c->seq = 0; c->sweeps_failed = 0; c->status = 1;

    XIicPs_Config *cfg = XIicPs_LookupConfig(XPAR_XIICPS_0_BASEADDR);
    if (!cfg || XIicPs_CfgInitialize(&iic, cfg, cfg->BaseAddress) != XST_SUCCESS) {
        c->status = 0xE0; c->err = 2; for (;;) {}
    }
    XIicPs_Reset(&iic);
    XIicPs_SetSClk(&iic, 100000);
    uint8_t ch = 0x80;                               /* PCA9548 channel 7: PMBus */
    if (send(MUX_ADDR, &ch, 1)) { c->status = 0xE0; c->err = 3; for (;;) {} }

    for (int p = 0; p < NPAGE; ++p) {                /* 1. scan */
        uint8_t m = 0; uint16_t v = 0, i = 0;
        int st = set_page((uint8_t)p);
        int s1 = st ? st : read_cmd(0x20, &m, 1);
        int s2 = st ? st : read_word(0x8B, &v);
        int s3 = st ? st : read_word(0x8C, &i);
        c->scan_mode[p] = m; c->scan_vout[p] = v; c->scan_iout[p] = i;
        c->scan_st[p] = (uint32_t)((-st) | (-s1) << 8 | (-s2) << 16 | (-s3) << 24);
    }
    c->status = 2;                                   /* scan done; logging */

    rec_t *ring = (rec_t *)RING_ADDR;
    uint32_t n = c->npages > NPAGE ? NPAGE : c->npages;
    uint64_t period = (uint64_t)c->period_us * (c->timer_hz / 1000000u);
    uint64_t next = ticks();
    c->t_start = next;
    for (uint32_t seq = 0;; ++seq) {
        __asm__ volatile("" ::: "memory");       /* re-read cmd: JTAG writes it */
        if (c->cmd == 0) break;
        while (ticks() < next) {}
        next += period;
        rec_t r;
        memset(&r, 0, sizeof r);
        r.t = ticks(); r.seq = seq;
        for (uint32_t k = 0; k < n; ++k) {
            uint8_t p = c->pages[k];
            if (set_page(p) || read_word(0x8B, &r.vout[p]) || read_word(0x8C, &r.iout[p])) {
                r.bad |= 1u << p;
                XIicPs_Reset(&iic); XIicPs_SetSClk(&iic, 100000);
                send(MUX_ADDR, &ch, 1);
            }
        }
        if (r.bad) c->sweeps_failed++;
        rec_t *dst = &ring[seq % RING_N];
        *dst = r;
        c->seq = seq + 1;
    }
    c->status = 2989;
    for (;;) {}
}
