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
 *                out_cap (words), values per batch (0: nsp; timeline: grid points x nsp), reserved[2]
 *   0x0100  result: out_words, records, err_code, err_pc, flagged, events_lo, events_hi, run_lo,
 *                   run_hi (global-timer ticks, 400 MHz, of the moment drain), job ticks lo, hi,
 *                   moments' byte offset (0x1000, or 0x10000 when they do not fit there), the job's
 *                   start (global timer) lo, hi
 *   0x1000  moments: doubles [batch][value][5] = n, mean, M2, M3, M4 (central sums); a larger set
 *           goes to 0x10000 (the program's place: copied to DDR before the run)
 *   0x6000  output words (as ssarun's), up to out_cap: 10 Ki words, or 58 Ki words through the
 *           program area (copied to DDR before the run) when the moments fit at 0x1000
 *   0x10000 the program (up to 48 Ki words)
 *
 * Program words: those of ssarun.c (ops 1-8), plus
 *   9 mask nw   DMA drain, moments: as op 7, but each record only adds its species counts
 *               (nsp of them, cb bits each, from word 1 on) to batch (record index mod batches),
 *               by Pebay's online update; records whose neg/overflow flags are set are counted in
 *               'flagged' (and still added)    -> output per lane in mask, at the end:
 *                                                 0x43 lane count[0..63] (records per slot)
 *  10 mask nw mode GN dseed_lo dseed_hi first[16] NW aoff[NW] nblob blob[nblob]
 *              timeline drain (docs/board_tier1.md): as op 7 (mode 0: copy) or op 9 (mode 2:
 *              moments, GN for the final record at T). Mode 4 adds nwords obs[nwords] after blob,
 *              reporting species then observables per grid time (version 5). Every PAUSE record
 *              (window w = its k field) is answered here: the window's actions (blob from aoff[w],
 *              none if aoff[w] is all ones; include/ssa_w5.h) on its counts, with the slot's
 *              division stream (w5_dstream(dseed, first[lane] + slot), continued across the slot's
 *              trajectories), then RESUME loading the new counts. Pause records are copied in mode
 *              0 and not added in mode 2 -> 0x50 lane pauses[0..63] per lane in mask, at the end
 *  11 mask nw mode GN NV nbar ntraj seed_lo seed_hi first[16] nxw x0[64 nxw]
 *              voxel-slot lanes (docs/voxel_lane.md): an ensemble, one trajectory per lane at a
 *              time (the 64 slots of a lane are the voxels of one trajectory). The tables, the
 *              timeline and the diffusion jobs' RNG states are loaded by the program before; for
 *              trajectory n of lane l (index first[l] + n) every slot k is loaded with counts x0[k];
 *              at n = 0 lane by lane, with RNG state w5_dstream(seed, 64 first[l] + k); after that the
 *              counts to every lane at once (SEL = mask) and LOAD_SLOT keeps the RNG (bit 8), so each
 *              slot's stream carries on, as the diffusion jobs' RNGs do. Run, drain (mode 0: copy the records; 2:
 *              moments of slots k < NV, value (g NV + k) nsp + i for grid index g, GN at T, batch
 *              (first[l] + n) mod batches), stop; then the lane's VX_ST must show nbar barriers and
 *              no error.  -> 0x56 lane trajectories bad dcycles_lo dcycles_hi draws_lo draws_hi
 *              per lane in mask, at the end
 */
#include <stdint.h>
#include <setjmp.h>
#include "xil_cache.h"
#include "xparameters.h"
#include "xil_mmu.h"
#include "ssa_w5.h"

#define REG         ((volatile uint32_t *)0x40000000u)
#define MB          ((volatile uint32_t *)0x40040000u)
#define GT          ((volatile uint32_t *)0xF8F00200u)
#define PROG_ADDR   0x02000000u
#define OUT_ADDR    0x08000000u
#define JOB_MAGIC   0x4A4F4231u          /* "JOB1" */
#define BOOT_MAGIC  0x55A0B007u
#if defined(SSA_W7_RAPID)
#define VERSION     40u
#elif defined(SSA_W7_RESTORE)
#define VERSION     39u
#elif defined(SSA_W7_OFFSET)
#define VERSION     38u
#elif defined(SSA_W7_RESIDENT)
#define VERSION     37u
#elif defined(SSA_W7_COMPILED)
#define VERSION     36u
#elif defined(SSA_W7_GROUPS)
#define VERSION     35u
#elif defined(SSA_W7_ENVELOPE)
#define VERSION     34u
#elif defined(SSA_W7_THIN)
#define VERSION     33u
#elif defined(SSA_W7_INCREMENTAL)
#define VERSION     32u
#elif defined(SSA_W7_VOLUME)
#define VERSION     31u
#elif defined(SSA_W7_PARALLEL)
#define VERSION     30u
#elif defined(SSA_W7_OVERLAP)
#define VERSION     29u
#elif defined(SSA_W7_SPARSE)
#define VERSION     28u
#elif defined(SSA_W7_EXT)
#define VERSION     27u
#elif defined(SSA_W7_GUARD)
#define VERSION     26u
#elif defined(SSA_W7_COMPACT)
#define VERSION     25u
#elif defined(SSA_W7_WINDOW)
#define VERSION     24u
#elif defined(SSA_W7_II2)
#define VERSION     23u
#elif defined(SSA_W7_BURST)
#define VERSION     22u
#elif defined(SSA_W7_QUAD)
#define VERSION     21u
#elif defined(SSA_W7_PAIR)
#define VERSION     20u
#elif defined(SSA_W7_PREFETCH)
#define VERSION     19u
#elif defined(SSA_W7_WIDE)
#define VERSION     18u
#elif defined(SSA_W7_FLOW)
#define VERSION     17u
#elif defined(SSA_W7_PIPE)
#define VERSION     16u
#elif defined(SSA_W7_MIG)
#define VERSION     15u
#elif defined(SSA_W7_DDR_HP)
#define VERSION     14u
#elif defined(SSA_W7_DDR_AUTO)
#define VERSION     13u
#elif defined(SSA_W7_PROPOSALS)
#define VERSION     12u
#elif defined(SSA_W7_DDR)
#define VERSION     11u
#elif defined(SSA_W7_AUTO)
#define VERSION     10u
#elif defined(SSA_W7_FIVE)
#define VERSION     9u              /* five lanes, six bits per lane in F001 */
#elif defined(SSA_W7_ARRAY)
#define VERSION     8u              /* W7 multi-lane jobs and result pages */
#elif defined(SSA_W7)
#define VERSION     7u              /* W7 FPGA dependency repair and profiling */
#else
#define VERSION     5u              /* 5: timeline observables (op 10 mode 4) */
#endif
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
#define MOM_BIG_W   ((0x40000 - 0x10000) / 4)
#define OUT_MAX_W   ((0x10000 - 0x6000) / 4)
#define OUT_BIG_W   ((0x40000 - 0x6000) / 4)   /* the program area too, when the moments leave it free */
#define PROG_MAX_W  ((0x40000 - 0x10000) / 4)

#define A_DONE      0x005u
#define A_SEL       0x007u
#define A_STG_X     0x010u
#define A_CMD       0x040u
#define A_RSP       0x03Fu
#define OP_RESUME   8u
#define A_RDSEL     0x048u
#define A_REC_POP   0x049u
#define A_REC_CNT   0x069u
#define A_REC       0x070u
#define A_DMA_BASE  0x00Bu
#define A_DMA_LOG2  0x00Cu
#define A_DMA_RD    0x00Du
#define A_DMA_WR    0x00Eu
#define A_DMA_ST    0x00Fu
#define A_RUN       0x004u
#define A_IDLE      0x006u
#define A_STG_RNG   0x020u
#define A_VX_ST     0x090u
#define A_VX_DCYC   0x091u
#define A_VX_DRAWS  0x092u
#define OP_LOAD_SLOT 1u
#define RING_ATTR   0x14DE6u             /* inner write-back, outer non-cacheable (see ssarun.c) */
#define PF          32u
#define TIMEOUT_S   1200.0
#define MAX_SP      W5_MAX_SP
#define MAX_B       64
#define MOM_CAP     (MOM_BIG_W / 2)       /* doubles */

static jmp_buf job_env;
static uint32_t *out, nout, out_cap, records, flagged, err_code, err_pc;
static uint64_t events, drain_ticks;
static uint32_t nsp, cb, nbatch, nval;
static double mom[MOM_CAP];               /* [batch][value][5] */
static double mean_low[MOM_CAP / 5];      /* low part of each timeline mean, local to this job */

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

#ifdef SSA_W7_DDR
#ifdef SSA_W7_DDR_HP
static inline void hp_barrier(void) { __asm__ volatile("dsb" ::: "memory"); }
#endif
#include "ssab_ddr.h"
#elif defined(SSA_W7)
#include "ssab.h"
#else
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

/* Plain and voxel jobs report counts only. */
static void fold(const uint32_t *w, uint32_t b, uint32_t v0)
{
    w5_fold_record(&mom[(b * nval + v0) * 5], w, nsp, cb, NULL);
}

/* a finished trajectory's statistics: events in bits 0..39, neg/overflow in 104..135 of the status
 * words, which follow the counts and the time */
static void tally(const uint32_t *w, uint32_t nw)
{
    const uint32_t *st = w + nw - 6;
    events += st[0] | ((uint64_t)(st[1] & 0xFFu) << 32);
    if ((st[3] >> 8) | (st[4] & 0xFFu)) flagged++;
}

static void add_moments(const uint32_t *w, uint32_t nw) { fold(w, records % nbatch, 0); tally(w, nw); }

/* Timeline mode: the state of the drain (op 10) */
static W5Rng tl_ds[16][64];
static uint32_t tl_pauses[16][64];
static const uint32_t *tl_aoff, *tl_blob, *tl_obs;
static uint32_t tl_nw, tl_nblob, tl_gn, tl_width;

/* A PAUSE record of lane l: the window's actions on its counts, then RESUME with them */
static void tl_resume(const uint32_t *w, uint32_t lane, uint32_t pc)
{
    const uint32_t slot = w[0] & 63u, win = w[0] >> 16;
    const uint32_t nxw = (nsp * cb + 31) / 32, mask = cb >= 32 ? 0xFFFFFFFFu : (1u << cb) - 1u;
    int64_t x[MAX_SP];
    for (uint32_t i = 0; i < nsp; ++i) {
        const uint32_t bit = i * cb, k = 1 + bit / 32, s = bit % 32;
        uint64_t v = w[k] | ((uint64_t)w[k + 1] << 32);
        x[i] = (uint32_t)(v >> s) & mask;
    }
    if (win >= tl_nw) fail(9, pc);
    if (tl_aoff[win] != 0xFFFFFFFFu) {
        if (tl_aoff[win] >= tl_nblob) fail(9, pc);
        w5_apply(tl_blob + tl_aoff[win], x, &tl_ds[lane][slot], (int64_t)mask);
    }
    uint32_t sx[MAX_SP];                    /* counts packed as stage2/host.py pack (cb bits each) */
    for (uint32_t i = 0; i < nxw; ++i) sx[i] = 0;
    for (uint32_t i = 0; i < nsp; ++i) {
        const uint32_t bit = i * cb, k = bit / 32, s = bit % 32;
        const uint64_t v = (uint64_t)x[i] << s;
        sx[k] |= (uint32_t)v;
        if (s + cb > 32) sx[k + 1] |= (uint32_t)(v >> 32);
    }
    const uint64_t t0 = ticks(), tmax = (uint64_t)(TIMEOUT_S * (XPAR_CPU_CORE_CLOCK_FREQ_HZ / 2.0));
    while (REG[A_RSP] >> lane & 1u)          /* the lane's previous RESUME not yet applied */
        if (ticks() - t0 > tmax) fail(10, pc);
    REG[A_SEL] = 1u << lane;
    for (uint32_t i = 0; i < nxw; ++i) REG[A_STG_X + i] = sx[i];
    REG[A_CMD] = (OP_RESUME << 28) | 0x100u | slot;
    tl_pauses[lane][slot]++;
}

/* Voxel ensembles (op 11): slots of the lattice, each lane's batch */
static uint32_t vx_nv, vx_batch[16];

/* Consume the DMA ring until every lane in mask is done, the DMA is idle and all is read.
 * mode 0: copy records to the output; 1: hash them; 2: moments; 3, 4: timeline copy, moments;
 * 5, 6: voxel copy, moments (cnt is kept across calls: op 11 clears it). */
static uint32_t cnt[16][64];
static uint64_t hsum[16];

static void dma_drain(uint32_t mask, uint32_t nw, int mode, uint32_t pc)
{
    const uint32_t base = REG[A_DMA_BASE], lg = REG[A_DMA_LOG2];
    const uint32_t rb = 1u << (lg - 3), nb = (nw + 1) / 2;
    const uint64_t *ring = (const uint64_t *)base;
    static uint32_t mapped_base, mapped_lg;
    if (nw > 64 || (mode >= 2 && 1 + (nsp * cb + 31) / 32 + 1 > nw)) fail(7, pc);
    if (mapped_base != base || mapped_lg != lg) {
        for (uint32_t a = base; a < base + (rb << 3); a += 0x100000u) Xil_SetTlbAttributes(a, RING_ATTR);
        mapped_base = base; mapped_lg = lg;
    }
    if (mode < 5)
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
                if (mode == 6) {                 /* voxel moments: a lane's slots are one trajectory */
                    const uint32_t kind = (w[0] >> 9) & 3u, slot = w[0] & 63u, g = kind == 0 ? tl_gn : w[0] >> 16;
                    if (kind == 2 || g > tl_gn) fail(11, pc);
                    if (slot < vx_nv) fold(w, vx_batch[lane], (g * vx_nv + slot) * nsp);
                    if (kind == 0) { tally(w, nw); cnt[lane][slot]++; }
                } else if (mode == 5) {
                    put(0x51, pc); put(lane, pc);
                    for (uint32_t i = 0; i < nw; ++i) put(w[i], pc);
                    if (((w[0] >> 9) & 3u) == 0) cnt[lane][w[0] & 63u]++;
                } else if (mode >= 3) {          /* timeline: 3 copy, 4 moments */
                    const uint32_t kind = (w[0] >> 9) & 3u;
                    if (kind == 2) tl_resume(w, lane, pc);
                    if (mode == 3) {
                        put(0x51, pc); put(lane, pc);
                        for (uint32_t i = 0; i < nw; ++i) put(w[i], pc);
                    } else if (kind != 2) {   /* a trajectory's records share a batch */
                        const uint32_t slot = w[0] & 63u, g = kind == 0 ? tl_gn : w[0] >> 16;
                        if (g > tl_gn) fail(11, pc);
                        const uint32_t batch = (lane * 64 + slot + cnt[lane][slot]) % nbatch;
                        const uint32_t base = batch * nval + g * tl_width;
                        if (!w5_fold_record_compensated(&mom[base * 5], w, nsp, cb, tl_obs, &mean_low[base]))
                            fail(14, pc);
                        if (kind == 0) { tally(w, nw); cnt[lane][slot]++; }
                    }
                } else if (mode == 2) {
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
    if (mode == 4)                       /* finished trajectories per slot */
        for (uint32_t l = 0; l < 16; ++l) {
            if (!(mask >> l & 1)) continue;
            put(0x43, pc); put(l, pc);
            for (int k = 0; k < 64; ++k) put(cnt[l][k], pc);
        }
    if (mode == 3 || mode == 4)
        for (uint32_t l = 0; l < 16; ++l) {
            if (!(mask >> l & 1)) continue;
            put(0x50, pc); put(l, pc);
            for (int k = 0; k < 64; ++k) put(tl_pauses[l][k], pc);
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
        } else if (op == 10) {
            if (prog_words - pc < 25) fail(9, pc);
            const uint32_t mask = prog[pc + 1], nw = prog[pc + 2], mode = prog[pc + 3];
            const uint64_t dseed = prog[pc + 5] | ((uint64_t)prog[pc + 6] << 32);
            const uint32_t *first = &prog[pc + 7];
            uint32_t q = pc + 23;
            tl_gn = prog[pc + 4];
            tl_nw = prog[q++];
            if (tl_nw >= prog_words - q) fail(9, pc);
            tl_aoff = &prog[q]; q += tl_nw;
            tl_nblob = prog[q++];
            if (tl_nblob > prog_words - q) fail(9, pc);
            tl_blob = &prog[q]; q += tl_nblob;
            if ((mode != 0 && mode != 2 && mode != 4) || nsp == 0 || nsp * cb > 32 * MAX_SP - 32) fail(9, pc);
            tl_obs = NULL;
            tl_width = nsp;
            if (mode == 4) {
                if (q >= prog_words) fail(13, pc);
                uint32_t words = prog[q++];
                if (words > prog_words - q || !w5_obs_valid(prog + q, words, nsp)) fail(13, pc);
                tl_obs = prog + q;
                tl_width += tl_obs[0];
                q += words;
            }
            if (mode && ((uint64_t)tl_gn + 1) * tl_width != nval) fail(11, pc);
            for (uint32_t l = 0; l < 16; ++l)
                for (uint32_t k = 0; k < 64; ++k) {
                    tl_ds[l][k] = w5_dstream(dseed, (uint64_t)first[l] + k);
                    tl_pauses[l][k] = 0;
                }
            dma_drain(mask, nw, mode ? 4 : 3, pc);
            pc = q;
        } else if (op == 11) {
            const uint32_t mask = prog[pc + 1], nw = prog[pc + 2], mode = prog[pc + 3], nbar = prog[pc + 6];
            const uint32_t ntraj = prog[pc + 7];
            const uint64_t seed = prog[pc + 8] | ((uint64_t)prog[pc + 9] << 32);
            const uint32_t *first = &prog[pc + 10];
            const uint32_t nxw = prog[pc + 26], *x0 = &prog[pc + 27];
            const uint32_t q = pc + 27 + 64 * nxw;
            tl_gn = prog[pc + 4];
            vx_nv = prog[pc + 5];
            if (q > prog_words || (mode != 0 && mode != 2) || nxw == 0 || nxw > MAX_SP || vx_nv == 0 || vx_nv > 64
                || (mask >> 16) != 0) fail(12, pc);
            if (mode == 2 && (nsp == 0 || (tl_gn + 1) * vx_nv * nsp != nval)) fail(11, pc);
            uint32_t bad[16] = {0};
            uint64_t dcyc[16] = {0}, draws[16] = {0};
            for (int l = 0; l < 16; ++l) for (int k = 0; k < 64; ++k) cnt[l][k] = 0;
            for (uint32_t n = 0; n < ntraj; ++n) {
                REG[A_RUN] = 0;
                const uint64_t t0 = ticks();
                while ((REG[A_IDLE] & mask) != mask)
                    if (ticks() - t0 > tmax) fail(3, pc);
                for (uint32_t l = 0; l < 16; ++l)
                    if (mask >> l & 1) vx_batch[l] = nbatch ? (uint32_t)(((uint64_t)first[l] + n) % nbatch) : 0;
                if (n == 0) {                    /* each lane's slots: counts and their seeded streams */
                    for (uint32_t l = 0; l < 16; ++l) {
                        if (!(mask >> l & 1)) continue;
                        REG[A_SEL] = 1u << l;
                        for (uint32_t k = 0; k < 64; ++k) {
                            const uint32_t *x = x0 + k * nxw;
                            for (uint32_t i = 0; i < nxw; ++i) REG[A_STG_X + i] = x[i];
                            const W5Rng r = w5_dstream(seed, 64 * (uint64_t)first[l] + k);
                            REG[A_STG_RNG + 0] = (uint32_t)r.s0; REG[A_STG_RNG + 1] = (uint32_t)(r.s0 >> 32);
                            REG[A_STG_RNG + 2] = (uint32_t)r.s1; REG[A_STG_RNG + 3] = (uint32_t)(r.s1 >> 32);
                            REG[A_CMD] = (OP_LOAD_SLOT << 28) | k;
                        }
                    }
                } else {                         /* the counts to every lane at once; the streams carry on */
                    REG[A_SEL] = mask;
                    for (uint32_t k = 0; k < 64; ++k) {
                        const uint32_t *x = x0 + k * nxw;
                        for (uint32_t i = 0; i < nxw; ++i)
                            if (k == 0 || x[i] != x[(int)i - (int)nxw]) REG[A_STG_X + i] = x[i];
                        REG[A_CMD] = (OP_LOAD_SLOT << 28) | 0x100u | k;
                    }
                }
                REG[A_RUN] = mask;
                dma_drain(mask, nw, mode == 0 ? 5 : 6, pc);
                REG[A_RUN] = 0;
                for (uint32_t l = 0; l < 16; ++l) {
                    if (!(mask >> l & 1)) continue;
                    REG[A_RDSEL] = l << 8;
                    const uint32_t st = REG[A_VX_ST];
                    if ((st & 0xFFFFu) != nbar || (st >> 16 & 1u)) bad[l]++;
                    dcyc[l] += REG[A_VX_DCYC];
                    draws[l] += REG[A_VX_DRAWS];
                }
            }
            for (uint32_t l = 0; l < 16; ++l) {
                if (!(mask >> l & 1)) continue;
                put(0x56, pc); put(l, pc); put(ntraj, pc); put(bad[l], pc);
                put((uint32_t)dcyc[l], pc); put((uint32_t)(dcyc[l] >> 32), pc);
                put((uint32_t)draws[l], pc); put((uint32_t)(draws[l] >> 32), pc);
                put(0x43, pc); put(l, pc);
                for (int k = 0; k < 64; ++k) put(cnt[l][k], pc);
            }
            pc = q;
        } else {
            fail(5, pc);
        }
    }
}

#endif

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
        nval = MB[W_JOB + 5];
        if (nval == 0) nval = nsp;
        const uint32_t mom_w = 10 * nval * nbatch, mom_at = mom_w <= MOM_MAX_W ? W_MOM : W_PROG;
        nout = 0; records = 0; flagged = 0; events = 0; drain_ticks = 0; err_code = 0; err_pc = 0;
        MB[W_PROGRESS] = 0;
        volatile uint32_t status = ST_DONE;
        if (pw > PROG_MAX_W || nsp > MAX_SP || nbatch == 0 || nbatch > MAX_B || cb == 0 || cb > 32
            || nval < nsp || nval > MOM_BIG_W / 10 / nbatch) {
            status = ST_ERROR; err_code = 8;
        } else {
            const uint32_t out_max = mom_at == W_MOM ? OUT_BIG_W : OUT_MAX_W;
            if (out_cap == 0 || out_cap > out_max) out_cap = out_max;
            for (uint32_t i = 0; i < pw; ++i) prog[i] = MB[W_PROG + i];
            for (uint32_t i = 0; i < 5 * nval * nbatch; ++i) mom[i] = 0.0;
            for (uint32_t i = 0; i < nval * nbatch; ++i) mean_low[i] = 0.0;
            if (setjmp(job_env) == 0) run_program(prog, pw);
            else status = ST_ERROR;
        }
        /* results, then the moments and output words, then status and done (last) */
#ifdef SSA_W7_EXT
        out = (uint32_t *)OUT_ADDR;
        if (err_code) nout = 0;
#endif
        for (uint32_t i = 0; i < nout; ++i) MB[W_OUT + i] = out[i];
        if (status == ST_DONE)
            for (uint32_t i = 0; i < 5 * nval * nbatch; ++i) {
                union { double d; uint64_t u; } v = { .d = mom[i] };
                mb_put64(mom_at + 2 * i, v.u);
            }
        MB[W_RES + 0] = nout; MB[W_RES + 1] = records; MB[W_RES + 2] = err_code; MB[W_RES + 3] = err_pc;
        MB[W_RES + 4] = flagged;
        mb_put64(W_RES + 5, events);
        mb_put64(W_RES + 7, drain_ticks);
        mb_put64(W_RES + 9, ticks() - tj);
        MB[W_RES + 11] = 4 * mom_at;
        mb_put64(W_RES + 12, tj);         /* the job's start (global timer): windows for the power log */
        MB[W_STATUS] = status;
        __asm__ volatile("dsb" ::: "memory");
        MB[W_DONE_SEQ] = seq;
        done = seq;
    }
}
