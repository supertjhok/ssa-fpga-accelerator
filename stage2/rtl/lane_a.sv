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
(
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
    // slot load (only while the pipeline is empty): counts, RNG state {s1, s0}; clears t, stats
    input  wire              ld_we,
    input  wire  [5:0]       ld_slot,
    input  wire  [N*CB-1:0]  ld_x,
    input  wire  [127:0]     ld_rng,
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
    output logic             all_done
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
    localparam int T_HM  = T_H + RL;          // h_j rounded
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
    always_ff @(posedge clk) begin
        x1 <= x_mem[issue];
        rng1 <= rng_mem[issue];
        slot1 <= issue;
        v1 <= run && gate;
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
    logic [6:0]    s_p [M];
    if (CONFIG) begin : g_cfg
        // every reaction gets the order-2 datapath; its type and operands are run-time inputs
        localparam int SB = (N > 1) ? $clog2(N) : 1;
        logic [CB-1:0] xs [N];
        for (genvar i = 0; i < N; i++) begin : g_xs
            assign xs[i] = x1[i*CB +: CB];
        end
        for (genvar j = 0; j < M; j++) begin : g_prop
            logic [CB-1:0] xa, xb; logic [1:0] rt_a;
            always_ff @(posedge clk) begin                     // T_OP - 1: select the operands
                xa <= xs[cfg_ra[j][SB-1:0]];
                xb <= xs[cfg_rb[j][SB-1:0]];
                rt_a <= cfg_rt[j];
            end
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
            dly #(.W(7), .N(T_P - T_HM)) d_s (.clk(clk), .d(hs), .q(s_p[j]));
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
            assign s_p[j] = 7'd0;
        end else if (RT[j] == 1) begin : g_o1
            logic signed [MC+CB+1:0] p;
            mulp #(.A(MC + 1), .B(CB + 1), .STAGES(LM)) u_p (.clk(clk), .a($signed({1'b0, cfg_c[j]})),
                .b($signed({1'b0, x_hm[RA[j]*CB +: CB]})), .p(p));
            assign Pv[j] = PW'(p[MC+CB-1:0]);
            assign s_p[j] = 7'd0;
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
            dly #(.W(7), .N(T_P - T_HM)) d_s (.clk(clk), .d(hs), .q(s_p[j]));
        end
    end
    end

    // e_j = bitlen(P_j) + s_j + ce_j; E = max, Emin = min over P_j > 0
    logic [PW-1:0]      P12 [M];
    logic [6:0]         s12 [M];
    logic signed [11:0] e12 [M];
    logic               nz12 [M];
    for (genvar j = 0; j < M; j++) begin : g_e
        always_ff @(posedge clk) begin
            P12[j] <= Pv[j];
            s12[j] <= s_p[j];
            nz12[j] <= (Pv[j] != 0);
            e12[j] <= 12'(bitlen64(64'(Pv[j]))) + 12'(s_p[j]) + 12'(cfg_ce[j]);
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
        logic [PW-1:0] P_d; logic [6:0] s_d; logic nz_d;
        dly #(.W(PW), .N(T_E - T_E1)) d_P (.clk(clk), .d(P12[j]), .q(P_d));
        dly #(.W(7),  .N(T_E - T_E1)) d_s (.clk(clk), .d(s12[j]), .q(s_d));
        dly #(.W(1),  .N(T_A1 - T_E1)) d_nz (.clk(clk), .d(nz12[j]), .q(nz_d));
        always_ff @(posedge clk) begin
            automatic logic signed [13:0] r = 14'(Et) - 14'(s_d) - 14'(cfg_ce[j]);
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
    always_ff @(posedge clk) begin
        t_rd <= t_mem[v_t ? slot_t : rd_slot];                // valid at T_TAU
        x_rd <= x_mem[v_x ? slot_x : rd_slot];                // valid at T_SUM
        rng_rd <= rng_mem[slot_x];
        st_rd <= st_mem[v_st ? slot_st : rd_slot];            // valid at T_BRK
        done_wb <= done[slot_st];                             // safe a cycle early: only this slot's
                                                              // own write-back changes it
        rd_done <= done[rd_slot];
        rd_absorbed <= absorbed_f[rd_slot];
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
    logic [63:0] t_new;
    logic [N*CB-1:0] x_new;
    logic [7:0] negc, ovfc;
    logic [127:0] rng_new;
    always_ff @(posedge clk) begin
        automatic logic [7:0] nn = 0, no = 0;
        brk <= big_s || (tsum >= cfg_tint);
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

    always_ff @(posedge clk) begin
        rec_valid <= 1'b0;
        t_we <= 1'b0;
        s_we <= 1'b0;
        if (rf_set) rf_left <= rf_n;
        if (ld_we) begin
            x_mem[ld_slot] <= ld_x;
            rng_mem[ld_slot] <= ld_rng;
            t_we <= 1'b1; t_wa <= ld_slot; t_wd <= 0;
            s_we <= 1'b1; s_wa <= ld_slot; s_wd <= 0;
            done[ld_slot] <= 1'b0;
            absorbed_f[ld_slot] <= 1'b0;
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
                    ev = ev + 1;
                    stl = stl + 32'(stall_b);
                    ng = ng + 16'(negc);
                    ov = ov + 16'(ovfc);
                end
            end
            st_fin = {gx, ov, ng, tr0, stl, ev};
            if (fin && rf_mode) begin                    // result record
                rec_valid <= 1'b1;
                rec_slot <= slot_wb;
                rec_absorbed <= !anynz_wb;
                rec_x <= x_fin;
                rec_t <= t_fin;
                rec_stats <= anynz_wb ? st_fin : st_rd;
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
        end
    end
endmodule

`default_nettype wire
