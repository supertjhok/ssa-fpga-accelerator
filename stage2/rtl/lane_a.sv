// Design A lane: ensemble direct method, all propensities recomputed every event, one event per
// clock, K_SLOTS trajectories interleaved round-robin (a slot issues every K_SLOTS cycles, and the
// pipeline is shorter than that, so there are no hazards and no forwarding).
//
// Bit-exact with the stage-1 specification stage1/ssa_model/lane_a.py `simulate` at the LaneConfig
// the package was generated with. Model-specific constants come from lane_model_pkg
// (stage2/gen_model.py).
//
// Timeline: T_x is the cycle (after issue) at which a registered value is valid. Slot state is
// read at issue (counts and RNG, for the propensities and draws) and again near the end (time,
// counts, RNG, statistics; each one cycle before it is used, into a register) -- safe because only
// this slot's own write-back, which comes after both reads, changes its state. The late read ports
// also serve the readout, so each slot memory has at most two read ports.
//
// Two builds from one source (package flag CONFIG):
//   CONFIG = 0: per-model lane; reaction structure and stoichiometry are elaboration constants.
//   CONFIG = 1: configurable lane for up to M reactions and N species; each reaction's type and
//               reactant species come from cfg_rt/cfg_ra/cfg_rb, the stoichiometry from a table
//               loaded through ld_d*. Unused reactions have C = 0 (propensity zero), unused
//               species count zero. A new network then needs no new bitstream.
//
// Every pipeline stage is one short step (one adder, one compare-select, one mux level, one
// multiplier stage); no stage chains several of them.
`default_nettype none

module lane_a
    import lane_model_pkg::*;
#(
    parameter int NFT = 0                     // reactions 0 .. NFT-1 can read a rate table (rate_table.sv,
                                              // docs/rational_lane.md; CONFIG = 1 only). 0: as without the option
) (
    input  wire              clk,
    input  wire              run,              // issue slots round-robin while high
    input  wire              gate,             // while low, issue pauses (holds its place): backpressure
    // slot refill (stage 3). With rf_mode set, a slot that finishes emits a result record and,
    // while the refill counter is nonzero, restarts at once from rf_x0, time 0, its RNG stream
    // continuing (the rule of stage1 lane_a.simulate); the counter counts down. At zero the slot
    // is done, as without refill.
    input  wire              rf_mode,
    input  wire  [N*CB-1:0]  rf_x0,
    input  wire              rf_set,           // load the refill counter (only while the pipeline is empty)
    input  wire  [31:0]      rf_n,
    output logic [31:0]      rf_left,
    output logic             rec_valid,        // one cycle per finished trajectory (rf_mode only)
    output logic [5:0]       rec_slot,
    output logic             rec_absorbed,
    output logic [N*CB-1:0]  rec_x,
    output logic [63:0]      rec_t,
    output logic [167:0]     rec_stats,
    // rate constants (mantissa C_j, MC bits, top bit set; exponent ce_j) and time format
    input  wire  [MC-1:0]    cfg_c  [M],
    input  wire  signed [9:0] cfg_ce [M],
    input  wire  [1:0]       cfg_rt [M],       // CONFIG = 1 only: 0 order-0, 1 x, 2 x*y, 3 x(x-1)/2
    input  wire  [7:0]       cfg_ra [M],       //   reactant species
    input  wire  [7:0]       cfg_rb [M],
    input  wire  [6:0]       cfg_ft,
    input  wire  [63:0]      cfg_tint,
    // NFT > 0 only (tie to 0 otherwise): reaction j reads its table at wa x[cfg_ra[j]] + wb x[cfg_rb[j]], with
    // the window's weights, and multiplies it by (cfg_tm[j]) 0: C_j, 1: C_j x[cfg_rm[j]], 2: table j + 1
    input  wire  [M-1:0]     cfg_tab,
    input  wire  [1:0]       cfg_tm [M],
    input  wire  [7:0]       cfg_rm [M],
    input  wire              tw_we,            // weights of table tb_j in window ct_wa <- tb_d[47:0] {wb, wa}
    input  wire              tb_we,            // table entry (only while the pipeline is empty)
    input  wire  [3:0]       tb_j,
    input  wire  [9:0]       tb_a,
    input  wire  [71:0]      tb_d,
    // slot load (only while the pipeline is empty): counts, RNG state {s1, s0}; clears t, stats
    input  wire              ld_we,
    input  wire  [5:0]       ld_slot,
    input  wire  [N*CB-1:0]  ld_x,
    input  wire  [127:0]     ld_rng,
    input  wire              ld_keep,          // keep the slot's RNG state (its stream carries on)
    // CONFIG = 1 only: stoichiometry table, one reaction (N signed bytes) per write
    input  wire              ld_dwe,
    input  wire  [7:0]       ld_daddr,
    input  wire  [N*8-1:0]   ld_ddata,
    // slot readout (only while the pipeline is empty): registered, valid one cycle after rd_slot
    input  wire  [5:0]       rd_slot,
    output logic [N*CB-1:0]  rd_x,
    output logic [63:0]      rd_t,
    output logic [167:0]     rd_stats,         // {gapx 32, ovf 16, neg 16, trunc0 32, stalls 32, events 40}
    output logic             rd_done,
    output logic             rd_absorbed,
    output logic             all_done,
    // ---- timeline mode (docs/board_tier1.md; CONFIG = 1 only, tie to 0 otherwise) ----
    // Each slot also keeps a grid clock (g, k), a window (w, its end nb, flags {wrap, pause}) and
    // a paused bit; its stop is the earliest of nb, g and T_end (window ends first at ties). An
    // attempt that reaches its stop, or finds every propensity zero, moves the slot to the stop
    // instead of making an event: GRID emits a record and steps g; WIN moves to the next window
    // (and pauses with a record if flagged); END emits the final record (refill or done).
    input  wire              tl_mode,
    input  wire  [63:0]      cfg_g0,           // first grid time
    input  wire  [63:0]      cfg_dg,           // grid step
    input  wire  [15:0]      cfg_gn,           // grid times (0: none)
    input  wire  [8:0]       cfg_wrap0,        // the window after one flagged wrap
    input  wire  [22:0]      cfg_trigger,      // enable, below, species[3:0], cut[16:0]
    input  wire  [6:0]       cfg_ramp,         // enable, falling, reaction[4:0]
    input  wire              ct_we,            // window constants (only while the pipeline is empty):
    input  wire  [8:0]       ct_wa,            //   reaction ct_j of window ct_wa <- {ce, C}; in CONFIG
    input  wire  [7:0]       ct_j,             //   lanes these replace cfg_c and cfg_ce
    input  wire  [MC+9:0]    ct_d,
    input  wire              dt_we,            // window table (only while the pipeline is empty):
    input  wire  [8:0]       dt_wa,            //   window dt_wa <- {wrap, pause, length}
    input  wire  [65:0]      dt_d,
    input  wire              rs_req,           // RESUME a paused slot (any time; one pending at a time):
    input  wire  [5:0]       rs_slot,          //   applied at the slot's next write-back while running,
    input  wire              rs_ld,            //   loading counts rs_x first if rs_ld
    input  wire  [N*CB-1:0]  rs_x,
    output logic             rs_busy,
    input  wire              ra_set,           // bulk RESUME (voxel lane, stage2/rtl/voxel_lane.sv): every slot
    input  wire  [N*CB-1:0]  ra_x,             //   that is paused resumes at its next write-back, loading ra_x,
    output logic [5:0]       ra_slot,          //   which must be the counts of slot ra_slot (the write-back slot)
    output logic             ra_busy,
    output logic [1:0]       rec_kind,         // 0 final, 1 grid, 2 pause
    output logic [15:0]      rec_k,            // grid index (final, grid) or the window that ended (pause)
    output logic             rd_paused
);
    import ssa_fn::*;
    localparam int K   = K_SLOTS;
    localparam int LV  = (M > 1) ? $clog2(M) : 1;          // prefix-sum up-sweep levels
    localparam int NLV = 2 * LV - 1;                        // up-sweep + down-sweep (Brent-Kung)
    localparam int MP  = 1 << LV;                           // M padded to a power of two (zeros)
    localparam int AW  = W + LV;                            // prefix sums < M * 2^W
    localparam int NTR = (M > 1) ? $clog2(M) : 1;           // 2-way max/min tree stages
    localparam int HW  = 2 * CB;                            // count-product width
    localparam int PW  = MC + 24;                           // P_j width (C_j x 24-bit h)
    localparam int SP  = 10;                                // segpoly latency
    localparam int RL  = 3;                                 // round_sig24 latency
    localparam int LM  = 3;                                 // 25x18 multiplier latency
    localparam int LMS = 6;                                 // 49x49 selection multiplier latency

    // ---- timeline ---------------------------------------------------------------------------
    localparam int T_RD  = 1;                 // slot counts, RNG
    localparam int T_RN  = 3;                 // r1, r2
    localparam int T_UX  = 6;                 // NegLog input
    localparam int T_NLP = T_UX + SP;         // ln1p polynomial
    localparam int T_L   = T_NLP + 2;
    localparam int T_LM  = T_L + RL;          // L rounded to 24 bits
    localparam int T_OP  = CONFIG ? 3 : 2;    // count-product operands (CONFIG: one more stage to select them)
    localparam int T_HP  = T_OP + LM;         // count product
    localparam int T_H   = T_HP + 1;          // h_j
    localparam int RX    = NFT > 0 ? 7 : 0;   // a weighted sum and its rate table take 7 cycles more than a count product
    localparam int T_HM  = T_H + RL + RX;     // h_j rounded
    localparam int T_P   = T_HM + LM;         // P_j = C_j * hm_j
    localparam int T_E1  = T_P + 1;           // e_j
    localparam int T_E   = T_E1 + NTR;        // E, Emin
    localparam int T_R   = T_E + 1;           // shift amounts, gap flag
    localparam int T_A1  = T_R + 1;
    localparam int T_A   = T_A1 + 1;          // A_j, truncation flags
    localparam int T_TC  = T_A + 1;           // truncation count
    localparam int T_PRE = T_A + LV;          // A0 (root of the up-sweep)
    localparam int T_PFX = T_A + NLV;         // all prefix sums
    localparam int T_N0  = T_PRE + 1;         // bitlen(A0)
    localparam int T_X   = T_N0 + 1;          // recip input, scaled A0, time shift
    localparam int T_RP  = T_X + SP;
    localparam int T_RM  = T_RP + RL;         // 1/A0 rounded to 24 bits
    localparam int T_SP  = T_X + LMS;         // r2 * A0
    localparam int T_TG  = T_SP + 1;          // selection target
    localparam int T_GT  = T_TG + 1;
    localparam int T_MU  = T_GT + 1;          // selected reaction
    localparam int T_D   = T_RM + 1;          // total time shift
    localparam int T_PR  = T_RM + LM;         // L * R
    localparam int T_BL  = T_PR + 1;
    localparam int T_TAU = T_BL + 2;          // tau, big (shift, then round)
    localparam int T_SUM = T_TAU + 1;         // t + tau
    localparam int T_BRK = T_SUM + 1;         // break decision, new counts, new RNG
    localparam int T_WB  = T_BRK;             // write-back at the end of this cycle
    // elaboration-time checks
    if (NFT > M || NFT > 16 || (NFT > 0 && (!CONFIG || CB != 17))) begin : g_chk_nft
        $error("NFT=%0d rate tables need a configurable lane with 17-bit counts", NFT);
    end
    if (K <= T_WB) begin : g_chk_k
        $error("K_SLOTS=%0d must exceed the pipeline depth %0d", K, T_WB);
    end
    if (K > 64) begin : g_chk_k64
        $error("K_SLOTS=%0d: slot indices are 6 bits", K);
    end
    if (T_MU > T_SUM || T_PFX > T_TG || T_LM > T_RM) begin : g_chk_order
        $error("selection result arrives after the update stage");
    end
    if (CB > 24) begin : g_chk_cb
        $error("CB=%0d: order-1 propensities are used unrounded, which needs CB <= HM = 24", CB);
    end
    localparam int PPD = 8;                   // stop update: cycles from write-back to its memory writes
    if (T_BRK + PPD >= K) begin : g_chk_pp
        $error("the stop update (%0d cycles after write-back at %0d) must finish before the slot's next issue (%0d)",
               PPD, T_BRK, K);
    end

    // ---- slot state -------------------------------------------------------------------------
    logic [N*CB-1:0] x_mem   [K];
    // t_mem and st_mem are written only through t_we/t_wa/t_wd and s_we/s_wa/s_wd, registered, one
    // cycle after the write-back decision (a slot is next read >= K cycles later). With the write
    // folded into the write-back logic, Vivado 2026.1 built them as RAMs that write every cycle,
    // the data being (write ? new : the RAM's own read of that slot a cycle earlier); a LOAD_SLOT
    // write that the read had just missed was then written over with the old value (seen on the
    // board as slot 0 keeping the previous run's time and stats: idle, every address tap is 0).
    logic [63:0]     t_mem   [K];
    logic [127:0]    rng_mem [K];
    logic [167:0]    st_mem  [K];
    logic            t_we, s_we;
    logic [5:0]      t_wa, s_wa;
    logic [63:0]     t_wd;
    logic [167:0]    s_wd;
    always_ff @(posedge clk) begin
        if (t_we) t_mem[t_wa] <= t_wd;
        if (s_we) st_mem[s_wa] <= s_wd;
    end
    logic [K-1:0]    done, absorbed_f;
    assign all_done = &done;

    // issue
    logic [5:0] issue;
    always_ff @(posedge clk) begin
        if (!run) issue <= 0;
        else if (gate) issue <= (issue == K - 1) ? 6'd0 : issue + 6'd1;
    end
    logic [N*CB-1:0] x1;
    logic [127:0]    rng1;
    logic [5:0]      slot1;
    logic            v1;
    logic [8:0]      w_mem [K];               // the slot's window (timeline mode), written by the stop update
    logic [8:0]      w1;
    always_ff @(posedge clk) begin
        x1 <= x_mem[issue];
        rng1 <= rng_mem[issue];
        w1 <= w_mem[issue];
        slot1 <= issue;
        v1 <= run && gate;
    end

    // ---- rate constants of the slot's window: c_now at T_HM, ce_now at T_P ------------------------
    logic [MC-1:0]      c_now  [M];
    logic [MC-1:0]      c_early [M];          // reactions with a table: at T_RD + 2
    logic signed [9:0]  ce_now [M];
    if (CONFIG) begin : g_ctab
        // one block RAM per reaction (512 windows x {ce, C}): read with the slot's window two cycles
        // before the multiply (address, then the RAM's output register); written only while idle
        logic [8:0] w_rd;
        dly #(.W(9), .N(T_HM - 2 - T_RD)) d_w (.clk(clk), .d(w1), .q(w_rd));
        for (genvar j = 0; j < M; j++) begin : g_r
            // a reaction with a table needs its constant early, for C_j x_m: read at once, valid at T_RD + 2
            localparam bit EARLY = j < NFT;
            wire [8:0] ct_a = ct_we ? ct_wa : EARLY ? w1 : w_rd;
            (* ram_style = "block" *) logic [MC+9:0] ctab [512];
            logic [MC+9:0] cq0, cq1;
            always_ff @(posedge clk) begin
                if (ct_we && ct_j == 8'(j)) ctab[ct_a] <= ct_d;
                cq0 <= ctab[ct_a];
                cq1 <= cq0;
            end
            assign c_early[j] = cq1[MC-1:0];
            dly #(.W(MC), .N(EARLY ? T_HM - T_RD - 2 : 0)) d_c (.clk(clk), .d(cq1[MC-1:0]), .q(c_now[j]));
            dly #(.W(10), .N(EARLY ? T_P - T_RD - 2 : T_P - T_HM)) d_ce (.clk(clk), .d(cq1[MC+9:MC]), .q(ce_now[j]));
        end
    end else begin : g_cfix
        for (genvar j = 0; j < M; j++) begin : g_r
            assign c_early[j] = cfg_c[j];
            assign c_now[j] = cfg_c[j];
            assign ce_now[j] = cfg_ce[j];
        end
    end

    // ---- RNG: two xoroshiro128** draws per event -----------------------------------------------
    logic [63:0] a5_0, a5_1, r1, r2;
    always_ff @(posedge clk) begin
        automatic logic [127:0] smid = xoro_next_state(rng1);
        a5_0 <= rng1[63:0] * 5;
        a5_1 <= smid[63:0] * 5;
    end
    always_ff @(posedge clk) begin
        r1 <= {a5_0[56:0], a5_0[63:57]} * 9;
        r2 <= {a5_1[56:0], a5_1[63:57]} * 9;
    end

    // ---- -ln u (NegLog): U = (r1 >> 11) + 1 in [1, 2^53] -------------------------------------
    logic [53:0] U4, U5;
    logic [6:0]  bl5;
    logic [52:0] X6;
    logic [5:0]  z1_6;
    logic        max6;
    always_ff @(posedge clk) begin
        U4 <= {1'b0, r1[63:11]} + 1;
        U5 <= U4;
        bl5 <= 7'(bitlen64(64'(U4)));
        z1_6 <= 6'(54 - bl5);                  // z1 = 53 - n + 1
        X6 <= 53'(U5 << (54 - bl5));           // (U << z1) - 2^53
        max6 <= U5[53];
    end
    logic [47:0] nlp;
    segpoly #(.SEL(0), .OW(48)) u_ln1p (.clk(clk), .X(64'(X6)), .y(nlp));
    logic [5:0] z1_d; logic max_d;
    dly #(.W(7), .N(T_NLP - T_UX)) d_z1 (.clk(clk), .d({max6, z1_6}), .q({max_d, z1_d}));
    // L = z1 ln2 - poly, over two stages (the constant multiply, then the subtract): L is needed
    // only at the waiting-time product, long after the selection path sets the pace
    logic [47:0] zl, nlp_r, Lval; logic max_r;
    always_ff @(posedge clk) begin
        zl <= 48'(z1_d * LN2);
        nlp_r <= nlp;
        max_r <= max_d;
        Lval <= max_r ? 48'd0 : zl - nlp_r;
    end
    logic [23:0] Lm; logic [6:0] sL;
    round_sig24 #(.IW(48)) u_rl (.clk(clk), .v(Lval), .m(Lm), .s(sL));

    // ---- propensities: P_j = C_j * round_sig(h_j, 24), valid at T_P --------------------------
    // Specialised per reaction type at elaboration: order 0 needs no multiplier, order 1 uses the
    // count itself (CB <= 24 bits, so rounding leaves it unchanged), order 2 forms the count
    // product on one DSP and rounds it.
    logic [PW-1:0] Pv  [M];
    logic [8:0]    s_p [M];
    if (CONFIG) begin : g_cfg
        // every reaction gets the order-2 datapath; its type and operands are run-time inputs
        localparam int SB = (N > 1) ? $clog2(N) : 1;
        logic [CB-1:0] xs [N];
        for (genvar i = 0; i < N; i++) begin : g_xs
            assign xs[i] = x1[i*CB +: CB];
        end
        logic [23:0] tab_m [M + 1];                            // table values at T_HM, for the reaction before
        logic [6:0]  tab_s [M + 1];
        for (genvar j = (NFT > 0 ? NFT : M); j <= M; j++) begin : g_none
            assign tab_m[j] = '0;
            assign tab_s[j] = '0;
        end
        for (genvar j = 0; j < M; j++) begin : g_prop
            logic [CB-1:0] xa, xb; logic [1:0] rt_a;
            always_ff @(posedge clk) begin                     // T_OP - 1: select the operands
                xa <= xs[cfg_ra[j][SB-1:0]];
                xb <= xs[cfg_rb[j][SB-1:0]];
                rt_a <= cfg_rt[j];
            end
            if (j < NFT) begin : g_table
                // cfg_tab, cfg_tm and cfg_r* are static while the lane runs
                wire prod = cfg_tab[j] && cfg_tm[j] == 2'd1;
                // the weights are read with the slot's window and meet the counts at the multipliers
                (* ram_style = "block" *) logic [47:0] wtab [512];
                logic [47:0] wq;
                // (separate addresses: with a shared one Vivado ties the write enable of a spare port high, which
                // stage2/check_ram_we.tcl refuses)
                always_ff @(posedge clk) begin
                    if (tw_we && tb_j == 4'(j)) wtab[ct_wa] <= tb_d[47:0];
                    wq <= wtab[w1];
                end
                logic signed [42:0] pa, pb;
                logic [34:0] u;
                mulp #(.A(25), .B(18), .STAGES(3)) u_pa (.clk(clk), .a($signed({1'b0, wq[23:0]})),
                    .b($signed({1'b0, xa})), .p(pa));
                mulp #(.A(25), .B(18), .STAGES(3)) u_pb (.clk(clk), .a($signed({1'b0, wq[47:24]})),
                    .b($signed({1'b0, xb})), .p(pb));
                always_ff @(posedge clk) u <= 35'((pa[40:0] + pb[40:0]) >> 6);        // wa + wb <= 2^24: below 2^41
                logic [23:0] fm; logic [6:0] fs;
                rate_table u_tab (.clk(clk), .u(u), .we(tb_we && tb_j == 4'(j)), .wa(tb_a), .wd(tb_d), .m(fm), .s(fs));
                assign tab_m[j] = fm;
                assign tab_s[j] = fs;
                // the count product, or C_j x_m, one cycle later than in a reaction without a table
                logic [CB-1:0] xm, xa2, xb2;
                wire [MC-1:0] c_e2 = c_early[j];               // valid at T_RD + 2, as xa2
                logic signed [CB:0] opa, opb;
                always_ff @(posedge clk) begin
                    xm <= xs[cfg_rm[j][SB-1:0]];
                    xa2 <= prod ? xm : xa;
                    xb2 <= xb;
                    if (prod) begin
                        opa <= $signed({1'b0, xa2});
                        opb <= $signed({1'b0, c_e2});
                    end else begin
                        opa <= (cfg_rt[j] == 0) ? (CB+1)'(1) : $signed({1'b0, xa2});
                        case (cfg_rt[j])
                            0, 1: opb <= (CB+1)'(1);
                            2:    opb <= $signed({1'b0, xb2});
                            default: opb <= $signed({1'b0, xa2}) - 1;
                        endcase
                    end
                end
                logic signed [2*CB+1:0] hp;
                mulp #(.A(CB + 1), .B(CB + 1), .STAGES(LM)) u_h (.clk(clk), .a(opa), .b(opb), .p(hp));
                logic [HW-1:0] h;
                always_ff @(posedge clk) h <= (!prod && cfg_rt[j] == 3) ? HW'(hp >>> 1) : HW'(hp);
                logic [23:0] hm0, hm1; logic [6:0] hs0, hs1;
                round_sig_sel #(.IW(HW)) u_rh (.clk(clk), .r17(prod), .v(h), .m(hm0), .s(hs0));
                dly #(.W(31), .N(RX - 1)) d_hm (.clk(clk), .d({hs0, hm0}), .q({hs1, hm1}));
                // P_j = F_j * (table value or count product)
                wire next = cfg_tab[j] && cfg_tm[j] == 2'd2;
                wire [MC-1:0] fac = next ? tab_m[j+1][23:7] : prod ? hm1[MC-1:0] : c_now[j];
                wire [23:0]   hm  = cfg_tab[j] ? fm : hm1;
                logic signed [MC+25:0] p;
                mulp #(.A(MC + 1), .B(25), .STAGES(LM)) u_p (.clk(clk), .a($signed({1'b0, fac})),
                    .b($signed({1'b0, hm})), .p(p));
                assign Pv[j] = p[PW-1:0];
                logic [8:0] s_t;
                always_ff @(posedge clk)
                    s_t <= !cfg_tab[j] ? 9'(hs1) : 9'(fs) + (next ? 9'(tab_s[j+1]) + 9'd7 : prod ? 9'(hs1) : 9'd0);
                dly #(.W(9), .N(T_P - T_HM - 1)) d_s (.clk(clk), .d(s_t), .q(s_p[j]));
            end else begin : g_mass
            logic signed [CB:0] opa, opb; logic [1:0] rt_b;
            always_ff @(posedge clk) begin                     // T_OP: form them
                opa <= (rt_a == 0) ? (CB+1)'(1) : $signed({1'b0, xa});
                case (rt_a)
                    0, 1: opb <= (CB+1)'(1);
                    2:    opb <= $signed({1'b0, xb});
                    default: opb <= $signed({1'b0, xa}) - 1;
                endcase
                rt_b <= rt_a;
            end
            logic [1:0] rt_h;
            dly #(.W(2), .N(T_HP - T_OP)) d_rt (.clk(clk), .d(rt_b), .q(rt_h));
            logic signed [2*CB+1:0] hp;
            mulp #(.A(CB + 1), .B(CB + 1), .STAGES(LM)) u_h (.clk(clk), .a(opa), .b(opb), .p(hp));
            logic [HW-1:0] h;
            always_ff @(posedge clk) h <= (rt_h == 3) ? HW'(hp >>> 1) : HW'(hp);
            logic [23:0] hm0, hm; logic [6:0] hs0, hs;
            if (HW > 24) begin : g_round
                round_sig24 #(.IW(HW)) u_rh (.clk(clk), .v(h), .m(hm0), .s(hs0));
            end else begin : g_exact
                dly #(.W(24), .N(RL)) d_h (.clk(clk), .d(24'(h)), .q(hm0));
                assign hs0 = 7'd0;
            end
            dly #(.W(31), .N(RX)) d_hm (.clk(clk), .d({hs0, hm0}), .q({hs, hm}));     // wait for the tables of the others
            logic signed [MC+25:0] p;
            mulp #(.A(MC + 1), .B(25), .STAGES(LM)) u_p (.clk(clk), .a($signed({1'b0, c_now[j]})),
                .b($signed({1'b0, hm})), .p(p));
            assign Pv[j] = p[PW-1:0];
            dly #(.W(9), .N(T_P - T_HM)) d_s (.clk(clk), .d(9'(hs)), .q(s_p[j]));
            end
        end
    end else begin : g_fixed
    // Specialised per reaction type at elaboration: order 0 needs no multiplier, order 1 uses the
    // count itself (CB <= 24 bits, so rounding leaves it unchanged), order 2 forms the count
    // product on one DSP and rounds it.
    logic [N*CB-1:0] x_hm;
    dly #(.W(N*CB), .N(T_HM - T_RD)) d_xhm (.clk(clk), .d(x1), .q(x_hm));   // order-1 operands
    for (genvar j = 0; j < M; j++) begin : g_prop
        if (RT[j] == 0) begin : g_o0
            logic [PW-1:0] p_r;
            always_ff @(posedge clk) p_r <= PW'(cfg_c[j]);
            assign Pv[j] = p_r;
            assign s_p[j] = '0;
        end else if (RT[j] == 1) begin : g_o1
            logic signed [MC+CB+1:0] p;
            mulp #(.A(MC + 1), .B(CB + 1), .STAGES(LM)) u_p (.clk(clk), .a($signed({1'b0, cfg_c[j]})),
                .b($signed({1'b0, x_hm[RA[j]*CB +: CB]})), .p(p));
            assign Pv[j] = PW'(p[MC+CB-1:0]);
            assign s_p[j] = '0;
        end else begin : g_o2
            logic signed [CB:0] opa, opb;
            always_ff @(posedge clk) begin
                opa <= $signed({1'b0, x1[RA[j]*CB +: CB]});
                if (RT[j] == 2) opb <= $signed({1'b0, x1[RB[j]*CB +: CB]});
                else            opb <= $signed({1'b0, x1[RA[j]*CB +: CB]}) - 1;
            end
            logic signed [2*CB+1:0] hp;
            mulp #(.A(CB + 1), .B(CB + 1), .STAGES(LM)) u_h (.clk(clk), .a(opa), .b(opb), .p(hp));
            logic [HW-1:0] h;
            always_ff @(posedge clk) h <= (RT[j] == 3) ? HW'(hp >>> 1) : HW'(hp);
            logic [23:0] hm; logic [6:0] hs;
            if (HW > 24) begin : g_round
                round_sig24 #(.IW(HW)) u_rh (.clk(clk), .v(h), .m(hm), .s(hs));
            end else begin : g_exact
                dly #(.W(24), .N(RL)) d_h (.clk(clk), .d(24'(h)), .q(hm));
                assign hs = 7'd0;
            end
            logic signed [MC+25:0] p;
            mulp #(.A(MC + 1), .B(25), .STAGES(LM)) u_p (.clk(clk), .a($signed({1'b0, cfg_c[j]})),
                .b($signed({1'b0, hm})), .p(p));
            assign Pv[j] = p[PW-1:0];
            dly #(.W(9), .N(T_P - T_HM)) d_s (.clk(clk), .d(9'(hs)), .q(s_p[j]));
        end
    end
    end

    // e_j = bitlen(P_j) + s_j + ce_j; E = max, Emin = min over P_j > 0
    // (s12 carries s_j + ce_j, so the shift amount below needs no second copy of ce_j)
    logic [PW-1:0]      P12 [M];
    logic signed [11:0] s12 [M];
    logic signed [11:0] e12 [M];
    logic               nz12 [M];
    for (genvar j = 0; j < M; j++) begin : g_e
        always_ff @(posedge clk) begin
            P12[j] <= Pv[j];
            s12[j] <= 12'(s_p[j]) + 12'(ce_now[j]);
            nz12[j] <= (Pv[j] != 0);
            e12[j] <= 12'(bitlen64(64'(Pv[j]))) + 12'(s_p[j]) + 12'(ce_now[j]);
        end
    end
    // 2-way max/min tree, one compare-select per stage. tmax[l-1] is level l; level 0 is e12
    // with zero propensities replaced by -inf (max) / +inf (min).
    logic signed [11:0] tmax [NTR][M], tmin [NTR][M];
    always_ff @(posedge clk) begin
        for (int l = 1; l <= NTR; l++) begin
            automatic int np = (M + (1 << (l - 1)) - 1) >> (l - 1);   // nodes at level l-1
            for (int g = 0; g < M; g++)
                if (2 * g < np) begin
                    automatic logic signed [11:0] a1, a2, b1, b2;
                    if (l == 1) begin
                        a1 = nz12[2*g] ? e12[2*g] : -12'sd2048;
                        b1 = nz12[2*g] ? e12[2*g] : 12'sd2047;
                        a2 = -12'sd2048; b2 = 12'sd2047;
                        if (2 * g + 1 < np && nz12[2*g+1]) begin a2 = e12[2*g+1]; b2 = e12[2*g+1]; end
                    end else begin
                        a1 = tmax[l-2][2*g]; b1 = tmin[l-2][2*g];
                        a2 = -12'sd2048; b2 = 12'sd2047;
                        if (2 * g + 1 < np) begin a2 = tmax[l-2][2*g+1]; b2 = tmin[l-2][2*g+1]; end
                    end
                    tmax[l-1][g] <= (a2 > a1) ? a2 : a1;
                    tmin[l-1][g] <= (b2 < b1) ? b2 : b1;
                end
        end
    end
    wire signed [11:0] Et = tmax[NTR-1][0], Emin_t = tmin[NTR-1][0];
    wire anynz_t = (Et != -12'sd2048);

    // A_j = P_j << (s_j + ce_j + W - E): computed as ({P_j, W zeros} >> r_j)[W-1:0], r_j = E - s_j - ce_j
    logic [6:0]   r16 [M];
    logic         gap16;
    logic [PW-1:0] P16 [M];
    logic [PW+W-1:0] y17 [M];
    logic [2:0]   rl17 [M];
    logic [W-1:0] A18 [M];
    logic         tr18 [M];
    for (genvar j = 0; j < M; j++) begin : g_a
        logic [PW-1:0] P_d; logic signed [11:0] s_d; logic nz_d;
        dly #(.W(PW), .N(T_E - T_E1)) d_P (.clk(clk), .d(P12[j]), .q(P_d));
        dly #(.W(12), .N(T_E - T_E1)) d_s (.clk(clk), .d(s12[j]), .q(s_d));
        dly #(.W(1),  .N(T_A1 - T_E1)) d_nz (.clk(clk), .d(nz12[j]), .q(nz_d));
        always_ff @(posedge clk) begin
            automatic logic signed [13:0] r = 14'(Et) - 14'(s_d);
            r16[j] <= (r < 0) ? 7'd0 : (r > 127) ? 7'd127 : 7'(r);
            P16[j] <= P_d;
        end
        always_ff @(posedge clk) begin
            y17[j] <= {P16[j], {W{1'b0}}} >> {r16[j][6:3], 3'b000};
            rl17[j] <= r16[j][2:0];
        end
        always_ff @(posedge clk) begin
            automatic logic [W-1:0] a = W'(y17[j] >> rl17[j]);
            A18[j] <= a;
            tr18[j] <= nz_d && (a == 0);
        end
    end
    always_ff @(posedge clk) gap16 <= (16'(Et) - 16'(Emin_t)) > 16'(W - 20) && anynz_t;

    // truncation count
    logic [7:0] tc19;
    always_ff @(posedge clk) begin
        automatic logic [7:0] c = 0;
        for (int j = 0; j < M; j++) c += 8'(tr18[j]);
        tc19 <= c;
    end

    // inclusive prefix sums, Brent-Kung over M padded with zeros to MP (the padding's adders and
    // registers are constants and vanish): LV up-sweep levels leave A0 at MP-1, LV-1 down-sweep
    // levels complete the rest. About 2M adders instead of M log M; A0 is as early as before, and
    // the other sums are needed only later, at the selection compare. One adder per stage.
    function automatic int bk_src(input int l, input int j);   // -1: pass through
        bk_src = -1;
        if (l <= LV) begin
            if ((j + 1) % (1 << l) == 0) bk_src = j - (1 << (l - 1));
        end else begin
            automatic int d = NLV + 1 - l;                       // LV-1 .. 1
            if ((j + 1) % (1 << d) == (1 << (d - 1)) && j >= (1 << d)) bk_src = j - (1 << (d - 1));
        end
    endfunction
    logic [AW-1:0] bk [NLV][MP];
    always_ff @(posedge clk) begin
        for (int l = 1; l <= NLV; l++)
            for (int j = 0; j < MP; j++) begin
                automatic int src = bk_src(l, j);
                automatic logic [AW-1:0] a, b;
                if (l == 1) begin
                    a = (j < M) ? AW'(A18[j]) : '0;
                    b = (src >= 0 && src < M) ? AW'(A18[src]) : '0;
                end else begin
                    a = bk[l-2][j];
                    b = (src >= 0) ? bk[l-2][src] : '0;
                end
                bk[l-1][j] <= a + b;
            end
    end
    wire [AW-1:0] A0 = bk[LV-1][MP-1];

    // ---- 1/A0, selection target, time shift ---------------------------------------------------
    logic [AW-1:0] A0n;
    logic [6:0]    n0;
    logic [62:0]   Xr;
    logic [47:0]   A0s;
    logic [4:0]    ssel;
    logic signed [12:0] sht;
    logic signed [11:0] E_d;
    dly #(.W(12), .N(T_N0 - T_E)) d_E (.clk(clk), .d(Et), .q(E_d));
    always_ff @(posedge clk) begin
        A0n <= A0;
        n0 <= 7'(bitlen64(64'(A0)));
    end
    always_ff @(posedge clk) begin
        automatic logic [63:0] xn = 64'(A0n) << (7'd64 - n0);
        automatic int ss = (n0 > WSEL) ? int'(n0) - WSEL : 0;
        Xr <= xn[62:0];
        ssel <= 5'(ss);
        A0s <= 48'(A0n >> ss);
        // sh = Ft - FL - FR - (n - 1) + W - E
        sht <= 13'(cfg_ft) - 13'(FL + FR) - (13'(n0) - 13'd1) + 13'(W) - 13'(E_d);
    end
    logic [34:0] Rraw;
    segpoly #(.SEL(1), .OW(35)) u_recip (.clk(clk), .X(64'(Xr)), .y(Rraw));
    logic [23:0] Rm; logic [6:0] sR;
    round_sig24 #(.IW(35)) u_rr (.clk(clk), .v(Rraw), .m(Rm), .s(sR));

    // selection: target = ((r2 >> 16) * (A0 >> ssel) >> 48) << ssel; mu = first j with prefix_j > target
    logic [63:0] r2_d;
    dly #(.W(64), .N(T_X - T_RN)) d_r2 (.clk(clk), .d(r2), .q(r2_d));
    logic signed [97:0] sp;
    mulp #(.A(49), .B(49), .STAGES(LMS)) u_sel (.clk(clk), .a($signed({1'b0, r2_d[63:16]})),
                                                 .b($signed({1'b0, A0s})), .p(sp));
    logic [4:0] ssel_d;
    dly #(.W(5), .N(T_SP - T_X)) d_ss (.clk(clk), .d(ssel), .q(ssel_d));
    logic [AW-1:0] target;
    always_ff @(posedge clk) target <= AW'(64'(sp[95:48]) << ssel_d);
    logic [AW-1:0] pre_d [M];
    for (genvar j = 0; j < M; j++) begin : g_pd
        dly #(.W(AW), .N(T_TG - T_PFX)) d_p (.clk(clk), .d(bk[NLV-1][j]), .q(pre_d[j]));
    end
    logic [M-1:0] gt;
    always_ff @(posedge clk) for (int j = 0; j < M; j++) gt[j] <= pre_d[j] > target;
    logic [7:0] mu;
    always_ff @(posedge clk) begin
        mu <= 8'(M - 1);
        for (int j = M - 1; j >= 0; j--) if (gt[j]) mu <= 8'(j);
    end

    // ---- waiting time: tau = round(L * R * 2^(sL + sR + sh)) --------------------------------------
    logic [23:0] Lm_d; logic [6:0] sL_d;
    dly #(.W(31), .N(T_RM - T_LM)) d_L (.clk(clk), .d({sL, Lm}), .q({sL_d, Lm_d}));
    logic signed [12:0] sht_d;
    dly #(.W(13), .N(T_RM - T_X)) d_sh (.clk(clk), .d(sht), .q(sht_d));
    logic signed [49:0] lr;
    mulp #(.A(25), .B(25), .STAGES(LM)) u_lr (.clk(clk), .a($signed({1'b0, Lm_d})), .b($signed({1'b0, Rm})), .p(lr));
    logic signed [13:0] dsum, dsum_d;
    always_ff @(posedge clk) dsum <= 14'(sL_d) + 14'(sR) + 14'(sht_d);
    dly #(.W(14), .N(T_PR - T_D)) d_d (.clk(clk), .d(dsum), .q(dsum_d));
    // shift amounts and their cases prepared here, so the next stage is register -> shifter only
    logic [47:0] prod; logic [6:0] blp; logic signed [13:0] dd;
    logic [5:0] shl, shr; logic neg_d, zl_d;
    always_ff @(posedge clk) begin
        automatic int s = (-dsum_d > 49) ? 49 : int'(-dsum_d);
        prod <= lr[47:0];
        blp <= 7'(bitlen64({16'b0, lr[47:0]}));   // unsigned: a size cast of signed lr would sign-extend
        dd <= dsum_d;
        neg_d <= (dsum_d < 0);
        zl_d <= (dsum_d > 63);                    // left shift out of range: tau = 0
        shl <= dsum_d[5:0];
        shr <= 6'(s - 1);                         // used only when dsum_d < 0, so s >= 1
    end
    // two stages: the shift, then (right shifts only) the rounding increment
    logic [63:0] tl, tr; logic neg_t, big_t;
    always_ff @(posedge clk) begin
        neg_t <= neg_d;
        big_t <= !neg_d && (prod != 0) && (14'(blp) + dd >= 14'sd63);
        tl <= (neg_d || zl_d) ? 64'd0 : (64'(prod) << shl);
        tr <= neg_d ? (64'(prod) >> shr) : 64'd0;
    end
    logic [63:0] tau; logic big;
    always_ff @(posedge clk) begin
        big <= big_t;
        tau <= neg_t ? (tr + 64'd1) >> 1 : tl;
    end

    // ---- end of the event: time, break decision, counts, RNG; write-back -------------------------
    // Late reads, each registered one cycle before use. While the pipeline is empty (stage valid
    // low) the same ports read rd_slot for the readout.
    logic [5:0] slot_t, slot_x, slot_st, slot_wb;
    logic v_t, v_x, v_st, v_wb;
    dly #(.W(7), .N(T_TAU - 1 - T_RD)) d_slt (.clk(clk), .d({v1, slot1}), .q({v_t, slot_t}));    // t read
    dly #(.W(7), .N(T_TAU - T_RD))     d_slx (.clk(clk), .d({v1, slot1}), .q({v_x, slot_x}));    // x, rng read
    dly #(.W(7), .N(T_SUM - T_RD))     d_sls (.clk(clk), .d({v1, slot1}), .q({v_st, slot_st}));  // stats read
    dly #(.W(7), .N(T_BRK - T_RD))     d_slw (.clk(clk), .d({v1, slot1}), .q({v_wb, slot_wb}));  // write-back
    logic [63:0]     t_rd;
    logic [N*CB-1:0] x_rd;
    logic [127:0]    rng_rd;
    logic [167:0]    st_rd;
    logic            done_wb;
    // timeline state of each slot (written only by the stop update below)
    logic [63:0]     stop_mem [K];
    logic [1:0]      sk_mem   [K];                            // stop kind: 0 window end, 1 grid, 2 T_end
    logic [63:0]     g_mem    [K];
    logic [15:0]     k_mem    [K];
    logic [63:0]     nb_mem   [K];
    logic [1:0]      wf_mem   [K];                            // {wrap, pause} of the current window
    logic [K-1:0]    paused = '0;                             // (lane_a has no reset: power-up values)
    logic [63:0]     lim;                                     // valid at T_SUM: the slot's stop (T_end
    logic [1:0]      sk_s;                                    // in the old mode)
    logic [63:0]     g_rd, nb_rd;                             // valid at T_BRK
    logic [15:0]     k_rd;
    logic [8:0]      wl_rd;
    logic [1:0]      wf_rd, sk_b;
    logic            paused_wb;
    always_ff @(posedge clk) begin
        t_rd <= t_mem[v_t ? slot_t : rd_slot];                // valid at T_TAU
        x_rd <= x_mem[v_x ? slot_x : rd_slot];                // valid at T_SUM
        rng_rd <= rng_mem[slot_x];
        lim <= tl_mode ? stop_mem[slot_x] : cfg_tint;
        sk_s <= sk_mem[slot_x];
        st_rd <= st_mem[v_st ? slot_st : rd_slot];            // valid at T_BRK
        done_wb <= done[slot_st];                             // safe a cycle early: only this slot's
                                                              // own write-back changes it
        paused_wb <= paused[slot_st];
        g_rd <= g_mem[slot_st];
        k_rd <= k_mem[slot_st];
        nb_rd <= nb_mem[slot_st];
        wl_rd <= w_mem[slot_st];
        wf_rd <= wf_mem[slot_st];
        sk_b <= sk_s;
        rd_done <= done[rd_slot];
        rd_absorbed <= absorbed_f[rd_slot];
        rd_paused <= paused[rd_slot];
    end
    assign rd_t = t_rd;
    assign rd_x = x_rd;
    assign rd_stats = st_rd;

    logic [63:0] tsum; logic big_s, stall_s;
    logic [63:0] t_fin, t_fin0;
    logic [N*CB-1:0] x_fin;
    always_ff @(posedge clk) begin
        t_fin0 <= t_rd;                     // the slot's time and counts, kept to write-back for the
        t_fin <= t_fin0;                    // result record of a finishing trajectory
        x_fin <= x_rd;
        tsum <= t_rd + tau;
        big_s <= big;
        stall_s <= (tau == 0);
    end
    logic [7:0] mu_d;
    dly #(.W(8), .N(T_SUM - T_MU)) d_mu (.clk(clk), .d(mu), .q(mu_d));
    // W5b linear thinning. Selection consumes r2[63:16]. Compare candidate
    // time with a uniform midpoint in (0,T), using the other 16 bits.
    wire signed [82:0] ramp_product;
    wire [80:0] ramp_cut;
    mulp #(.A(65), .B(18), .STAGES(LMS)) u_ramp (
        .clk(clk), .a($signed({1'b0, cfg_tint})), .b($signed({1'b0, r2_d[15:0], 1'b1})), .p(ramp_product));
    dly #(.W(81), .N(T_SUM - T_SP)) d_ramp (.clk(clk), .d(ramp_product[80:0]), .q(ramp_cut));
    logic null_wb;
    always_ff @(posedge clk)
        null_wb <= tl_mode && cfg_ramp[6] && mu_d == {3'b0, cfg_ramp[4:0]}
                   && (({tsum, 17'b0} < ramp_cut) ^ cfg_ramp[5]);
    // stoichiometry of the selected reaction, valid at T_SUM: a constant table, or (CONFIG) a
    // loaded table read two cycles earlier
    logic signed [7:0] dlt [N];
    if (CONFIG) begin : g_dcfg
        logic [N*8-1:0] dmem [M];
        logic [7:0] mu_e;
        logic [N*8-1:0] d_rd0, d_rd;
        dly #(.W(8), .N(T_SUM - 2 - T_MU)) d_mue (.clk(clk), .d(mu), .q(mu_e));
        always_ff @(posedge clk) begin                         // read, then a register: the table
            if (ld_dwe) dmem[ld_daddr] <= ld_ddata;            // may sit in BRAM, whose clock-to-out
            d_rd0 <= dmem[mu_e];                               // would otherwise share a cycle with
            d_rd <= d_rd0;                                     // the count update
        end
        for (genvar i = 0; i < N; i++) begin : g_d
            assign dlt[i] = d_rd[i*8 +: 8];
        end
    end else begin : g_dfix
        always_comb for (int i = 0; i < N; i++) dlt[i] = 8'(DELTA[int'(mu_d) * N + i]);
    end
    logic brk, stall_b;
    logic [63:0] t_new, stop_b;
    logic [N*CB-1:0] x_new;
    // A false-to-true crossing is tested on the two sides of a committed
    // reaction. A RESUME that remains above threshold cannot fire again.
    wire [CB-1:0] trig_before = x_fin[cfg_trigger[20:17]*CB +: CB];
    wire [CB-1:0] trig_after  = x_new[cfg_trigger[20:17]*CB +: CB];
    wire trigger_edge = cfg_trigger[22] &&
        (((trig_before < cfg_trigger[16:0]) ^ cfg_trigger[21]) &&
         ((trig_after >= cfg_trigger[16:0]) ^ cfg_trigger[21]));
    logic [7:0] negc, ovfc;
    logic [127:0] rng_new;
    always_ff @(posedge clk) begin
        automatic logic [7:0] nn = 0, no = 0;
        brk <= big_s || (tsum >= lim);
        stop_b <= lim;
        stall_b <= stall_s;
        t_new <= tsum;
        for (int i = 0; i < N; i++) begin
            automatic logic signed [CB+1:0] v = $signed({2'b00, x_rd[i*CB +: CB]}) + (CB+2)'(dlt[i]);
            x_new[i*CB +: CB] <= v[CB-1:0];
            if (v < 0) nn++;
            if (v > $signed((CB+2)'((1 << CB) - 1))) no++;
        end
        negc <= nn;
        ovfc <= no;
        rng_new <= xoro_next_state(xoro_next_state(rng_rd));
    end
    logic anynz_wb, gap_wb; logic [7:0] tc_wb;
    dly #(.W(1), .N(T_BRK - T_E)) d_an (.clk(clk), .d(anynz_t), .q(anynz_wb));
    dly #(.W(1), .N(T_BRK - T_R)) d_gp (.clk(clk), .d(gap16), .q(gap_wb));
    dly #(.W(8), .N(T_BRK - T_TC)) d_tc (.clk(clk), .d(tc19), .q(tc_wb));

    // stop update request from the write-back (cycle after it): 0 grid step, 1 next window, 2 start
    localparam logic [1:0] PP_GRID = 2'd0, PP_WIN = 2'd1, PP_INIT = 2'd2;
    logic        pp_v;
    logic [1:0]  pp_op;
    logic [5:0]  pp_slot;
    logic [63:0] pp_g, pp_nb;
    logic [15:0] pp_k;
    logic [8:0]  pp_w;
    logic [1:0]  pp_wf;
    // pending RESUME
    logic             rs_pend = 1'b0, rs_ld_r;
    logic [5:0]       rs_slot_r;
    logic [N*CB-1:0]  rs_x_r;
    assign rs_busy = rs_pend;
    // pending bulk RESUME: one bit per slot, cleared at the slot's next write-back
    logic [K-1:0]     ra_pend = '0;
    assign ra_busy = |ra_pend;
    assign ra_slot = slot_wb;
    always_ff @(posedge clk) begin
        if (ra_set) ra_pend <= '1;
        else if (v_wb) ra_pend[slot_wb] <= 1'b0;
    end

    always_ff @(posedge clk) begin
        rec_valid <= 1'b0;
        t_we <= 1'b0;
        s_we <= 1'b0;
        pp_v <= 1'b0;
        pp_g <= g_rd; pp_k <= k_rd; pp_nb <= nb_rd; pp_w <= wl_rd; pp_wf <= wf_rd; pp_slot <= slot_wb;
        if (rf_set) rf_left <= rf_n;
        if (rs_req && !rs_pend) begin
            rs_pend <= 1'b1; rs_slot_r <= rs_slot; rs_ld_r <= rs_ld; rs_x_r <= rs_x;
        end
        if (ld_we) begin
            x_mem[ld_slot] <= ld_x;
            if (!ld_keep) rng_mem[ld_slot] <= ld_rng;
            t_we <= 1'b1; t_wa <= ld_slot; t_wd <= 0;
            s_we <= 1'b1; s_wa <= ld_slot; s_wd <= 0;
            done[ld_slot] <= 1'b0;
            absorbed_f[ld_slot] <= 1'b0;
            paused[ld_slot] <= 1'b0;
            pp_v <= 1'b1; pp_op <= PP_INIT; pp_slot <= ld_slot;
        end else if (v_wb && !done_wb && paused_wb) begin
            // a paused slot changes nothing until its RESUME (dropped if it names a running slot)
            if (rs_pend && rs_slot_r == slot_wb) begin
                if (rs_ld_r) x_mem[slot_wb] <= rs_x_r;
                paused[slot_wb] <= 1'b0;
                rs_pend <= 1'b0;
            end else if (ra_pend[slot_wb]) begin
                x_mem[slot_wb] <= ra_x;
                paused[slot_wb] <= 1'b0;
            end
        end else if (v_wb && !done_wb) begin
            automatic logic [39:0] ev = st_rd[39:0];
            automatic logic [31:0] stl = st_rd[71:40], tr0 = st_rd[103:72], gx = st_rd[167:136];
            automatic logic [15:0] ng = st_rd[119:104], ov = st_rd[135:120];
            automatic logic fin = !anynz_wb || brk;
            automatic logic [167:0] st_fin;
            if (anynz_wb) begin
                tr0 = tr0 + 32'(tc_wb);
                gx = gx + 32'(gap_wb);
                if (!brk) begin
                    stl = stl + 32'(stall_b);
                    if (!null_wb) begin
                        ev = ev + 1;
                        ng = ng + 16'(negc);
                        ov = ov + 16'(ovfc);
                    end
                end
            end
            st_fin = {gx, ov, ng, tr0, stl, ev};
            if (rs_pend && rs_slot_r == slot_wb) rs_pend <= 1'b0;
            if (!tl_mode) begin
                if (fin && rf_mode) begin                    // result record
                    rec_valid <= 1'b1;
                    rec_slot <= slot_wb;
                    rec_absorbed <= !anynz_wb;
                    rec_x <= x_fin;
                    rec_t <= t_fin;
                    rec_stats <= anynz_wb ? st_fin : st_rd;
                    rec_kind <= 2'd0;
                    rec_k <= 16'd0;
                end
                if (fin && rf_mode && rf_left != 0) begin    // refill: the next trajectory of this slot
                    rf_left <= rf_left - 32'd1;
                    x_mem[slot_wb] <= rf_x0;
                    t_we <= 1'b1; t_wa <= slot_wb; t_wd <= 0;
                    s_we <= 1'b1; s_wa <= slot_wb; s_wd <= 0;
                    rng_mem[slot_wb] <= rng_new;
                end else if (!anynz_wb) begin                // absorbed: nothing else changes
                    done[slot_wb] <= 1'b1;
                    absorbed_f[slot_wb] <= 1'b1;
                end else begin
                    if (brk) begin                           // t + tau >= T_end: stop, t unchanged
                        done[slot_wb] <= 1'b1;
                    end else begin
                        x_mem[slot_wb] <= x_new;
                        t_we <= 1'b1; t_wa <= slot_wb; t_wd <= t_new;
                        rng_mem[slot_wb] <= rng_new;
                    end
                    s_we <= 1'b1; s_wa <= slot_wb; s_wd <= st_fin;
                end
            end else if (!fin) begin                         // timeline mode: an event
                if (!null_wb) begin
                    x_mem[slot_wb] <= x_new;
                    if (trigger_edge) begin
                        // 512 is outside the nine-bit window table. The
                        // window, grid clock and next stop remain unchanged.
                        rec_valid <= 1'b1; rec_kind <= 2'd2; rec_k <= 16'd512;
                        rec_slot <= slot_wb; rec_absorbed <= 1'b0;
                        rec_x <= x_new; rec_t <= t_new; rec_stats <= st_fin;
                        paused[slot_wb] <= 1'b1;
                    end
                end
                t_we <= 1'b1; t_wa <= slot_wb; t_wd <= t_new;
                rng_mem[slot_wb] <= rng_new;
                s_we <= 1'b1; s_wa <= slot_wb; s_wd <= st_fin;
            end else begin                                   // timeline mode: the slot reaches its stop
                rng_mem[slot_wb] <= rng_new;
                t_we <= 1'b1; t_wa <= slot_wb; t_wd <= stop_b;
                s_we <= 1'b1; s_wa <= slot_wb; s_wd <= st_fin;
                rec_slot <= slot_wb;
                rec_absorbed <= !anynz_wb;
                rec_x <= x_fin;
                rec_t <= stop_b;
                rec_stats <= st_fin;
                rec_k <= k_rd;
                pp_v <= 1'b1;
                case (sk_b)
                    2'd1: begin                              // grid time
                        rec_valid <= 1'b1; rec_kind <= 2'd1;
                        pp_op <= PP_GRID;
                    end
                    2'd0: begin                              // window end
                        if (wf_rd[0]) begin
                            rec_valid <= 1'b1; rec_kind <= 2'd2; rec_k <= 16'(wl_rd);
                            paused[slot_wb] <= 1'b1;
                        end
                        pp_op <= PP_WIN;
                    end
                    default: begin                           // T_end: the final record
                        rec_valid <= 1'b1; rec_kind <= 2'd0;
                        pp_v <= 1'b0;
                        if (rf_mode && rf_left != 0) begin
                            rf_left <= rf_left - 32'd1;
                            x_mem[slot_wb] <= rf_x0;
                            t_wd <= 0;
                            s_wd <= 0;
                            pp_v <= 1'b1; pp_op <= PP_INIT;
                        end else begin
                            done[slot_wb] <= 1'b1;
                        end
                    end
                endcase
            end
        end
    end

    // ---- stop update (timeline mode): the slot's next grid time, window and stop ----------------------
    // q1: grid step and next window index; q2: window table read; q3: its output register;
    // q4: window end sum; q5: saturation; q6: the three compares; q7: select and write (PPD cycles
    // after the write-back, before the slot's next issue reads w_mem).
    localparam logic [63:0] NEVER = '1;
    (* ram_style = "block" *) logic [65:0] dtab [512];
    logic        q1_v, q2_v, q3_v, q4_v, q5_v, q6_v;
    logic [1:0]  q1_op, q2_op, q3_op, q4_op;
    logic [5:0]  q1_s, q2_s, q3_s, q4_s, q5_s, q6_s;
    logic [64:0] q1_gs;
    logic [15:0] q1_k1, q1_k, q2_k, q3_k, q4_k, q5_k, q6_k;
    logic [8:0]  q1_wn, q2_w, q3_w, q4_w, q5_w, q6_w;
    logic [63:0] q1_g, q1_nb, q1_base, q2_g, q2_nb, q2_base, q3_g, q3_nb, q3_base, q4_g, q4_nb, q5_g, q5_nb, q6_g, q6_nb;
    logic [1:0]  q1_wf, q2_wf, q3_wf, q4_wf, q5_wf, q6_wf;
    logic [65:0] q2_d, q3_d;
    logic [64:0] q4_sum;
    logic        q6_nbg, q6_nbt, q6_gt;
    wire  [8:0]  dt_a = dt_we ? dt_wa : q1_wn;
    always_ff @(posedge clk) begin
        // q1
        q1_v <= pp_v; q1_op <= pp_op; q1_s <= pp_slot;
        q1_gs <= {1'b0, pp_g} + {1'b0, cfg_dg};
        q1_k1 <= pp_k + 16'd1;
        q1_k <= pp_k; q1_g <= pp_g; q1_nb <= pp_nb; q1_wf <= pp_wf;
        q1_wn <= (pp_op == PP_INIT) ? 9'd0 : pp_wf[1] ? cfg_wrap0 : pp_w + 9'd1;
        q1_base <= (pp_op == PP_INIT) ? 64'd0 : pp_nb;
        if (pp_op == PP_GRID) q1_wn <= pp_w;
        // q2: grid time done; window table read
        if (dt_we) dtab[dt_a] <= dt_d;
        q2_d <= dtab[dt_a];
        q2_v <= q1_v; q2_op <= q1_op; q2_s <= q1_s; q2_w <= q1_wn; q2_base <= q1_base; q2_nb <= q1_nb; q2_wf <= q1_wf;
        case (q1_op)
            PP_GRID: begin q2_g <= (q1_k1 >= cfg_gn || q1_gs[64]) ? NEVER : q1_gs[63:0]; q2_k <= q1_k1; end
            PP_INIT: begin q2_g <= (cfg_gn != 0) ? cfg_g0 : NEVER; q2_k <= 16'd0; end
            default: begin q2_g <= q1_g; q2_k <= q1_k; end
        endcase
        // q3
        q3_d <= q2_d;
        q3_v <= q2_v; q3_op <= q2_op; q3_s <= q2_s; q3_w <= q2_w; q3_base <= q2_base; q3_nb <= q2_nb;
        q3_wf <= q2_wf; q3_g <= q2_g; q3_k <= q2_k;
        // q4: the new window's end
        q4_sum <= {1'b0, q3_base} + {1'b0, q3_d[63:0]};
        q4_v <= q3_v; q4_op <= q3_op; q4_s <= q3_s; q4_g <= q3_g; q4_k <= q3_k;
        q4_w <= q3_w; q4_nb <= q3_nb;
        q4_wf <= (q3_op == PP_GRID) ? q3_wf : q3_d[65:64];
        // q5
        q5_v <= q4_v; q5_s <= q4_s; q5_g <= q4_g; q5_k <= q4_k; q5_w <= q4_w; q5_wf <= q4_wf;
        q5_nb <= (q4_op == PP_GRID) ? q4_nb : q4_sum[64] ? NEVER : q4_sum[63:0];
        // q6
        q6_v <= q5_v; q6_s <= q5_s; q6_g <= q5_g; q6_k <= q5_k; q6_w <= q5_w; q6_wf <= q5_wf; q6_nb <= q5_nb;
        q6_nbg <= q5_nb <= q5_g;
        q6_nbt <= q5_nb <= cfg_tint;
        q6_gt <= q5_g < cfg_tint;
        // q7: write
        if (q6_v) begin
            g_mem[q6_s] <= q6_g;
            k_mem[q6_s] <= q6_k;
            nb_mem[q6_s] <= q6_nb;
            w_mem[q6_s] <= q6_w;
            wf_mem[q6_s] <= q6_wf;
            if (q6_nbg && q6_nbt) begin stop_mem[q6_s] <= q6_nb; sk_mem[q6_s] <= 2'd0; end
            else if (q6_gt)       begin stop_mem[q6_s] <= q6_g;  sk_mem[q6_s] <= 2'd1; end
            else                  begin stop_mem[q6_s] <= cfg_tint; sk_mem[q6_s] <= 2'd2; end
        end
    end
endmodule

`default_nettype wire
