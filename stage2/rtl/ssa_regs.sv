// Register map of ssa_top (32-bit word addresses). Mirrored in stage2/host.py; change both.
//
// Global
//   ID       0x000  RO  32'h55A0_0001
//   GEOM     0x001  RO  {L, M, N, K_SLOTS} (bytes, L in 31:24)
//   GEOM2    0x002  RO  {16'b0, MC, CB}
//   RUN      0x004  RW  bit l: lane l issues slots while set
//   DONE     0x005  RO  bit l: every slot of lane l has reached T_end
//   IDLE     0x006  RO  bit l: lane l stopped and its pipeline drained (loads, model writes and
//                       readout are allowed only then)
//   SEL      0x007  RW  bit l: lane l takes the commands below (several bits: broadcast)
//   ERR      0x008  RW1C bit 0: a command reached a selected lane that was not idle (it was skipped)
//   RDST     0x009  RO  bit 0: the readout buffers hold the slot named by the last RDSEL write
// Staging (every lane keeps a copy; a command uses it)
//   STG_X    0x010..0x01F  counts, N x CB bits packed from bit 0 of word 0
//   STG_RNG  0x020..0x023  RNG state {s1, s0}, s0 in words 0-1
//   STG_D    0x024..0x02B  one stoichiometry row, N signed bytes packed from bit 0
//   STG_C    0x02C  {ce (10 bits, signed) at MC+9:MC, C mantissa at MC-1:0}
//   STG_RC   0x02D  {rb at 17:10, ra at 9:2, rt at 1:0}
//   STG_FT   0x02E  time fraction bits Ft (7 bits)
//   STG_TL   0x030, STG_TH 0x031  T_end as a fixed-point integer (64 bits)
// Commands, to the lanes in SEL
//   CMD      0x040  WO  {op at 31:28, idx at 7:0}
//              op 1 LOAD_SLOT   slot idx <- STG_X, STG_RNG; clears its time, statistics and done flag
//              op 2 LOAD_STOICH stoichiometry row idx <- STG_D
//              op 3 SET_REACT   reaction idx <- STG_C, STG_RC
//              op 4 SET_TIME    Ft, T_end <- STG_FT, STG_TL/TH
// Readout
//   RDSEL    0x048  WO  {lane at 15:8, slot at 5:0}; RDST.0 rises when the buffers below hold it
//   RD_X     0x050..0x05F  counts, as STG_X
//   RD_T     0x060, 0x061  final time (64 bits)
//   RD_ST    0x062..0x067  statistics {gapx 32, ovf 16, neg 16, trunc0 32, stalls 32, events 40}
//   RD_FL    0x068  {absorbed, done}
//
// Bus: one write or one read per cycle; a read returns bus_rdata with bus_rvalid 5 + BP cycles
// after bus_re (BP: ssa_top's broadcast stages).
package ssa_regs;
    localparam logic [31:0] ID_VALUE = 32'h55A0_0001;
    localparam logic [11:0] A_ID = 12'h000, A_GEOM = 12'h001, A_GEOM2 = 12'h002, A_RUN = 12'h004,
                            A_DONE = 12'h005, A_IDLE = 12'h006, A_SEL = 12'h007, A_ERR = 12'h008,
                            A_RDST = 12'h009,
                            A_STG_X = 12'h010, A_STG_RNG = 12'h020, A_STG_D = 12'h024, A_STG_C = 12'h02C,
                            A_STG_RC = 12'h02D, A_STG_FT = 12'h02E, A_STG_TL = 12'h030, A_STG_TH = 12'h031,
                            A_CMD = 12'h040, A_RDSEL = 12'h048,
                            A_RD_X = 12'h050, A_RD_T = 12'h060, A_RD_ST = 12'h062, A_RD_FL = 12'h068;
    localparam logic [3:0] OP_LOAD_SLOT = 4'd1, OP_LOAD_STOICH = 4'd2, OP_SET_REACT = 4'd3,
                           OP_SET_TIME = 4'd4;
endpackage
