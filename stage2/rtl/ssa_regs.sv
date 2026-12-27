// Register map of ssa_top (32-bit word addresses). Mirrored in stage2/host.py; change both.
//
// Global
//   ID       0x000  RO  32'h55A0_0004
//   GEOM     0x001  RO  {L, M, N, K_SLOTS} (bytes, L in 31:24)
//   GEOM2    0x002  RO  {VXMASK, MC, CB}: bit l of VXMASK (31:16) set: lane l is a voxel-slot lane
//   RUN      0x004  RW  bit l: lane l issues slots while set
//   DONE     0x005  RO  bit l: every slot of lane l has reached T_end
//   IDLE     0x006  RO  bit l: lane l stopped and its pipeline drained (loads, model writes and
//                       readout are allowed only then)
//   SEL      0x007  RW  bit l: lane l takes the commands below (several bits: broadcast)
//   ERR      0x008  RW1C bit 0: a command reached a selected lane that was not idle (it was skipped)
//   RDST     0x009  RO  bit 0: the readout buffers hold the slot named by the last RDSEL write
// Record DMA (records stream to a ring in memory through the AXI4 write master; rec_dma.sv)
//   DMA_CTL  0x00A  RW  bit 0: enable (the record mux takes head records from every lane; REC_POP
//                       is then not to be used). Write bit 1: clear the pointers and counters
//                       (only while disabled and DMA_ST.idle)
//   DMA_BASE 0x00B  RW  ring base address (bytes, aligned to the ring size)
//   DMA_LOG2 0x00C  RW  ring size: 2^n bytes, 7 <= n <= 30
//   DMA_RD   0x00D  RW  beats (8 bytes) the consumer has read, free-running; the writer never
//                       passes DMA_RD + ring beats
//   DMA_WR   0x00E  RO  beats written to memory (write responses received), free-running
//   DMA_ST   0x00F  RO  bit 0 idle: every lane's FIFO and head empty, nothing in the mux, the beat
//                       FIFO or in flight; bits 31:16: records sent (mod 2^16)
//   DMA_NREC 0x003  RO  records sent (32 bits)
//   A record is RW/2 beats (RW words, word 0 in bits 31:0 of beat 0), word 0 carrying the lane in
//   bits 15:12. Records are contiguous in the ring and may wrap at its end.
// Staging (every lane keeps a copy; a command uses it)
//   STG_X    0x010..0x01F  counts, N x CB bits packed from bit 0 of word 0
//   STG_RNG  0x020..0x023  RNG state {s1, s0}, s0 in words 0-1
//   STG_D    0x024..0x02B  one stoichiometry row, N signed bytes packed from bit 0
//   STG_C    0x02C  {ce (10 bits, signed) at MC+9:MC, C mantissa at MC-1:0}
//   STG_RC   0x02D  {tm at 28:27, rm at 26:19, tab at 18, rb at 17:10, ra at 9:2, rt at 1:0}; tab: the propensity
//                   comes from the reaction's rate table at the weighted sum of the counts of ra and rb, times
//                   (tm) 0: the constant, 1: the constant and the count of rm, 2: the next reaction's table value
//                   (images with rate tables, docs/rational_lane.md)
//   STG_FT   0x02E  time fraction bits Ft (7 bits)
//   STG_TL   0x030, STG_TH 0x031  T_end as a fixed-point integer (64 bits)
//   STG_N    0x032  refill count
// Staging for timeline mode (docs/board_tier1.md)
//   STG_W    0x033  window index (SET_REACT writes that window's constants; SET_WIN its entry)
//   STG_DL/DH 0x034/0x035  window length (64 bits; all ones: unbounded)
//   STG_WF   0x036  window flags {wrap at 1, pause at 0}
//   STG_GL/GH 0x037/0x038  first grid time G0;  STG_DGL/DGH 0x039/0x03A  grid step
//   STG_GN   0x03B  grid times (0: none);  STG_WRAP 0x03C  the window after a wrap
//              W5b direct lanes: GN[22:16] = {ramp enable, falling, reaction[4:0]}
//              WRAP[31:9] = {trigger enable, below, species[3:0], cut[16:0]}
//              Trigger PAUSE records use k=512 with post-reaction counts, time and stats.
//   RSP      0x03F  RO  bit l: lane l holds a RESUME not yet applied
// Commands, to the lanes in SEL
//   CMD      0x040  WO  {op at 31:28, idx at 7:0}
//              op 1 LOAD_SLOT   slot idx <- STG_X, STG_RNG (data bit 8: keep the slot's RNG state, its stream
//                               carries on); clears its time, statistics and done flag
//              op 2 LOAD_STOICH stoichiometry row idx <- STG_D
//              op 3 SET_REACT   reaction idx <- STG_C, STG_RC
//              op 4 SET_TIME    Ft, T_end <- STG_FT, STG_TL/TH
//              op 5 SET_X0      refill counts <- STG_X
//              op 6 SET_REFILL  refill counter <- STG_N (trajectories to start after the loaded ones)
//              op 7 SET_MODE    idx bit 0: refill mode (finished trajectories go to the record
//                               FIFO and slots restart while the refill counter lasts); bit 1:
//                               timeline mode (grid, windows, pauses; records always on)
//              op 3 SET_REACT   writes window STG_W's constants (0 in the old mode)
//              op 8 RESUME      {ld at 8, slot at 5:0}: unpause the slot at its next write-back,
//                               loading STG_X first if ld. Allowed while running; one per lane at a
//                               time (a second one while RSP is set is skipped, with ERR)
//              op 9 SET_WIN     window STG_W <- {STG_WF, STG_D}
//              op 13 SET_TAB    {reaction at 27:24, entry at 9:0}: that reaction's rate-table entry <- STG_D[71:0]
//              op 14 SET_TWT    {reaction at 27:24}: its weights in window STG_W <- STG_D[47:0] {wb 24, wa 24}
//              op 10 SET_GRID   G0, grid step, grid times, wrap window <- staging
// Readout
//   RDSEL    0x048  WO  {lane at 15:8, slot at 5:0}; RDST.0 rises when the buffers below hold it
//   RD_X     0x050..0x05F  counts, as STG_X
//   RD_T     0x060, 0x061  final time (64 bits)
//   RD_ST    0x062..0x067  statistics {gapx 32, ovf 16, neg 16, trunc0 32, stalls 32, events 40}
//   RD_FL    0x068  {paused, absorbed, done}
//   REC_CNT  0x069  records in the lane's FIFO, 0 while the head record is being fetched
//   RF_LEFT  0x06A  refill counter
//   REC      0x070..0x08F  head record: word 0 {k at 31:16, kind at 10:9 (0 final, 1 grid, 2 pause),
//                   absorbed at 8, slot at 5:0} (k: grid index, or the window that ended), then the counts (as
//                   STG_X), the time (2 words), the statistics (6 words, as RD_ST)
//   REC_POP  0x049  WO  {lane at 7:0}: drop that lane's head record
// Voxel-slot lanes (docs/voxel_lane.md; GEOM2's VXMASK). Commands to other lanes are ignored; reads give 0.
//   STG_V    0x0A0..0x0A3  one diffusion table entry (128 bits)
//   CMD op 11 VX_CFG  {target at 26:24, addr at 13:0}: the unit's table `target` at addr <- STG_V:
//                     0 neighbours (voxel; 6 x {valid, voxel 6}), 1 leave map (species x 16 + neighbours),
//                     2 split map (r), 3 table parameters {n_norm, v_fix 32, p_fix 33}, 4 alias entry
//                     {table, column 4, entry 5} <- {threshold 28, alias 5}, 5 job RNG (j = v H + rank of the
//                     hopping species) <- {s1, s0}, 6 barrier kind of window addr <- {division, half steps 2}
//                     (3: 1 at the first and the last barrier, else 2; all windows start at 3)
//   CMD op 12 VX_SET  idx bit 0: voxel mode; hop mask <- STG_V[N-1:0], barriers <- STG_V[47:32]
//                     (T_end / h + 1), a division's thin-pass masks <- STG_V[64 + 16 k +: N] (k < 4; 0 ends).
//                     Load the slots after it (LOAD_SLOT restarts the barrier count).
//   VX_RA    0x0A4  WO  job index of the RNG readback (any lane; VX_R holds it 8 cycles later)
//   VX_ST    0x090  RO  {err at 16 (more species hop than the unit holds: no diffusion), barriers 15:0}
//   VX_DCYC  0x091  RO  cycles in barriers;  VX_DRAWS 0x092  RO  diffusion draws (this trajectory)
//   VX_R     0x094..0x097  RO  job VX_RA's RNG state {s1, s0} (only while the lane is idle)
// (RD_*, REC_CNT, RF_LEFT, REC and VX_* read the lane named by the last RDSEL write.)
//
// Bus: one write or one read per cycle; a read returns bus_rdata with bus_rvalid 5 + BP cycles
// after bus_re (BP: ssa_top's broadcast stages).
package ssa_regs;
    localparam logic [31:0] ID_VALUE = 32'h55A0_0004;
    localparam logic [11:0] A_ID = 12'h000, A_GEOM = 12'h001, A_GEOM2 = 12'h002, A_RUN = 12'h004,
                            A_DONE = 12'h005, A_IDLE = 12'h006, A_SEL = 12'h007, A_ERR = 12'h008,
                            A_RDST = 12'h009, A_DMA_CTL = 12'h00A, A_DMA_BASE = 12'h00B,
                            A_DMA_LOG2 = 12'h00C, A_DMA_RD = 12'h00D, A_DMA_WR = 12'h00E,
                            A_DMA_ST = 12'h00F, A_DMA_NREC = 12'h003,
                            A_STG_X = 12'h010, A_STG_RNG = 12'h020, A_STG_D = 12'h024, A_STG_C = 12'h02C,
                            A_STG_RC = 12'h02D, A_STG_FT = 12'h02E, A_STG_TL = 12'h030, A_STG_TH = 12'h031,
                            A_STG_N = 12'h032, A_REC_POP = 12'h049, A_REC_CNT = 12'h069, A_RF_LEFT = 12'h06A,
                            A_REC = 12'h070, A_LANE_LO = 12'h050, A_LANE_HI = 12'h09F,
                            A_CMD = 12'h040, A_RDSEL = 12'h048,
                            A_RD_X = 12'h050, A_RD_T = 12'h060, A_RD_ST = 12'h062, A_RD_FL = 12'h068,
                            A_STG_W = 12'h033, A_STG_DL = 12'h034, A_STG_DH = 12'h035, A_STG_WF = 12'h036,
                            A_STG_GL = 12'h037, A_STG_GH = 12'h038, A_STG_DGL = 12'h039, A_STG_DGH = 12'h03A,
                            A_STG_GN = 12'h03B, A_STG_WRAP = 12'h03C, A_RSP = 12'h03F,
                            A_STG_V = 12'h0A0, A_VX_RA = 12'h0A4, A_VX_ST = 12'h090, A_VX_DCYC = 12'h091,
                            A_VX_DRAWS = 12'h092, A_VX_R = 12'h094;
    localparam logic [3:0] OP_LOAD_SLOT = 4'd1, OP_LOAD_STOICH = 4'd2, OP_SET_REACT = 4'd3,
                           OP_SET_TIME = 4'd4, OP_SET_X0 = 4'd5, OP_SET_REFILL = 4'd6,
                           OP_SET_MODE = 4'd7, OP_RESUME = 4'd8, OP_SET_WIN = 4'd9, OP_SET_GRID = 4'd10,
                           OP_VX_CFG = 4'd11, OP_VX_SET = 4'd12, OP_SET_TAB = 4'd13, OP_SET_TWT = 4'd14;
endpackage
