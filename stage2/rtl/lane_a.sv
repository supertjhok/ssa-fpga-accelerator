// Design A lane: ensemble direct method, all propensities recomputed every event, one event per
// clock, K_SLOTS trajectories interleaved round-robin (a slot issues every K_SLOTS cycles, and the
// pipeline is shorter than that, so there are no hazards and no forwarding).
//
// Bit-exact with the stage-1 specification stage1/ssa_model/lane_a.py `simulate` at its default
// LaneConfig. Model-specific constants come from lane_model_pkg (stage2/gen_model.py).
//
// Timeline: T_x is the cycle (after issue) at which a registered value is valid. Slot state is
// read twice: at issue (counts and RNG, for the propensities and draws) and again near the end
// (time, counts, RNG, statistics) -- safe because only this slot's own write-back, which comes
// after both reads, changes its state.
`default_nettype none

module lane_a
    import lane_model_pkg::*;
(
    input  wire              clk,
    input  wire              run,              // issue slots round-robin while high
    // rate constants (mantissa C_j, MC bits, top bit set; exponent ce_j) and time format
    input  wire  [MC-1:0]    cfg_c  [M],
    input  wire  signed [9:0] cfg_ce [M],
    input  wire  [6:0]       cfg_ft,
    input  wire  [63:0]      cfg_tint,
    // slot load (only while the pipeline is empty): counts, RNG state {s1, s0}; clears t, stats
    input  wire              ld_we,
    input  wire  [5:0]       ld_slot,
    input  wire  [N*CB-1:0]  ld_x,
    input  wire  [127:0]     ld_rng,
    // slot readout (asynchronous)
    input  wire  [5:0]       rd_slot,
    output logic [N*CB-1:0]  rd_x,
    output logic [63:0]      rd_t,
    output logic [167:0]     rd_stats,         // {gapx 32, ovf 16, neg 16, trunc0 32, stalls 32, events 40}
    output logic             rd_done,
    output logic             rd_absorbed,
    output logic             all_done
);
    import ssa_fn::*;
    localparam int K = K_SLOTS;
    localparam int LV  = (M > 1) ? $clog2(M) : 1;          // prefix-sum levels
    localparam int AW  = W + LV;                            // prefix sums < M * 2^W
    localparam int NTR = (M <= 4) ? 1 : (M <= 16) ? 2 : (M <= 64) ? 3 : 4;   // 4-way max/min tree stages
    localparam int SP  = 10;                                // segpoly latency
    localparam int LM  = 3;                                 // 25x25 multiplier latency
    localparam int LMS = 6;                                 // 49x49 selection multiplier latency

    // ---- timeline ---------------------------------------------------------------------------
    localparam int T_RD  = 1;                 // slot counts, RNG
    localparam int T_R5  = 2;                 // s0*5 for both draws
    localparam int T_RN  = 3;                 // r1, r2
    localparam int T_U   = 4, T_UB = 5, T_UX = 6;
    localparam int T_NLP = T_UX + SP;         // ln1p polynomial
    localparam int T_L   = T_NLP + 1;
    localparam int T_LM  = T_L + 2;           // L rounded to 24 bits
    localparam int T_OP  = 2;                 // multiplier operands
    localparam int T_HP  = T_OP + LM;         // count product
    localparam int T_H   = T_HP + 1;          // h_j
    localparam int T_HM  = T_H + 2;           // h_j rounded
    localparam int T_P   = T_HM + LM;         // P_j = C_j * hm_j
    localparam int T_E1  = T_P + 1;           // e_j
    localparam int T_E   = T_E1 + NTR;        // E, Emin
    localparam int T_R   = T_E + 1;           // shift amounts, gap flag
    localparam int T_A1  = T_R + 1;
    localparam int T_A   = T_A1 + 1;          // A_j, truncation flags
    localparam int T_TC  = T_A + 1;           // truncation count
    localparam int T_PRE = T_A + LV;          // prefix sums, A0
    localparam int T_N0  = T_PRE + 1;         // bitlen(A0)
    localparam int T_X   = T_N0 + 1;          // recip input, scaled A0, time shift
    localparam int T_RP  = T_X + SP;
    localparam int T_RM  = T_RP + 2;          // 1/A0 rounded to 24 bits
    localparam int T_SP  = T_X + LMS;         // r2 * A0
    localparam int T_TG  = T_SP + 1;          // selection target
    localparam int T_GT  = T_TG + 1;
    localparam int T_MU  = T_GT + 1;          // selected reaction
    localparam int T_D   = T_RM + 1;          // total time shift
    localparam int T_PR  = T_RM + LM;         // L * R
    localparam int T_BL  = T_PR + 1;
    localparam int T_TAU = T_BL + 1;          // tau, big
    localparam int T_SUM = T_TAU + 1;         // t + tau
    localparam int T_BRK = T_SUM + 1;         // break decision, new counts, new RNG
    localparam int T_WB  = T_BRK;             // write-back at the end of this cycle
    // elaboration-time checks
    if (K <= T_WB) begin : g_chk_k
        $error("K_SLOTS=%0d must exceed the pipeline depth %0d", K, T_WB);
    end
    if (T_MU > T_SUM) begin : g_chk_mu
        $error("selection result arrives after the update stage");
    end

    // ---- slot state -------------------------------------------------------------------------
    logic [N*CB-1:0] x_mem   [K];
    logic [63:0]     t_mem   [K];
    logic [127:0]    rng_mem [K];
    logic [167:0]    st_mem  [K];
    logic [K-1:0]    done, absorbed_f;
    assign all_done = &done;
    assign rd_x = x_mem[rd_slot];
    assign rd_t = t_mem[rd_slot];
    assign rd_stats = st_mem[rd_slot];
    assign rd_done = done[rd_slot];
    assign rd_absorbed = absorbed_f[rd_slot];

    // issue
    logic [5:0] issue;
    always_ff @(posedge clk) begin
        if (!run) issue <= 0;
        else issue <= (issue == K - 1) ? 6'd0 : issue + 1;
    end
    logic [N*CB-1:0] x1;
    logic [127:0]    rng1;
    logic [5:0]      slot1;
    logic            v1;
    always_ff @(posedge clk) begin
        x1 <= x_mem[issue];
        rng1 <= rng_mem[issue];
        slot1 <= issue;
        v1 <= run;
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
    logic [47:0] Lval;
    always_ff @(posedge clk) Lval <= max_d ? 48'd0 : 48'(z1_d * LN2) - nlp;
    logic [23:0] Lm; logic [6:0] sL;
    round_sig24 #(.IW(48)) u_rl (.clk(clk), .v(Lval), .m(Lm), .s(sL));

    // ---- propensities ------------------------------------------------------------------------
    logic signed [24:0] opa [M], opb [M];
    logic signed [49:0] hp  [M];
    logic [47:0]        h   [M];
    logic [23:0]        hm  [M];
    logic [6:0]         hs  [M];
    logic signed [42:0] Pp  [M];
    for (genvar j = 0; j < M; j++) begin : g_prop
        always_ff @(posedge clk) begin
            automatic logic [CB-1:0] xa = x1[RA[j]*CB +: CB];
            automatic logic [CB-1:0] xb = x1[RB[j]*CB +: CB];
            case (RT[j])
                0: begin opa[j] <= 25'sd1; opb[j] <= 25'sd1; end
                1: begin opa[j] <= $signed({1'b0, xa}); opb[j] <= 25'sd1; end
                2: begin opa[j] <= $signed({1'b0, xa}); opb[j] <= $signed({1'b0, xb}); end
                default: begin opa[j] <= $signed({1'b0, xa}); opb[j] <= $signed({1'b0, xa}) - 25'sd1; end
            endcase
        end
        mulp #(.A(25), .B(25), .STAGES(LM)) u_h (.clk(clk), .a(opa[j]), .b(opb[j]), .p(hp[j]));
        always_ff @(posedge clk) h[j] <= (RT[j] == 3) ? 48'(hp[j] >>> 1) : 48'(hp[j]);
        round_sig24 #(.IW(48)) u_rh (.clk(clk), .v(h[j]), .m(hm[j]), .s(hs[j]));
        mulp #(.A(MC + 1), .B(25), .STAGES(LM)) u_p (.clk(clk), .a($signed({1'b0, cfg_c[j]})),
                                                    .b($signed({1'b0, hm[j]})), .p(Pp[j]));
    end

    // e_j = bitlen(P_j) + s_j + ce_j; E = max, Emin = min over P_j > 0
    logic [41:0]        P12 [M];
    logic [6:0]         s12 [M];
    logic signed [11:0] e12 [M];
    logic               nz12 [M];
    for (genvar j = 0; j < M; j++) begin : g_e
        logic [6:0] s_d;
        dly #(.W(7), .N(T_P - T_HM)) d_s (.clk(clk), .d(hs[j]), .q(s_d));
        always_ff @(posedge clk) begin
            automatic logic [41:0] p = 42'(Pp[j]);
            P12[j] <= p;
            s12[j] <= s_d;
            nz12[j] <= (p != 0);
            e12[j] <= 12'(bitlen64(64'(p))) + 12'(s_d) + 12'(cfg_ce[j]);
        end
    end
    // 4-way max/min tree
    // level l of the tree is tmax[l-1] (level 0 is read directly from e12/nz12)
    logic signed [11:0] tmax [NTR][M], tmin [NTR][M];
    always_ff @(posedge clk) begin
        for (int l = 1; l <= NTR; l++)
            for (int g = 0; g < M; g++) begin
                automatic logic signed [11:0] mx = -12'sd2048, mn = 12'sd2047;
                for (int i = 0; i < 4; i++)
                    if (4 * g + i < M) begin
                        automatic logic signed [11:0] a, b;
                        if (l == 1) begin
                            a = nz12[4*g+i] ? e12[4*g+i] : -12'sd2048;
                            b = nz12[4*g+i] ? e12[4*g+i] : 12'sd2047;
                        end else begin
                            a = tmax[l-2][4*g+i];
                            b = tmin[l-2][4*g+i];
                        end
                        if (a > mx) mx = a;
                        if (b < mn) mn = b;
                    end
                tmax[l-1][g] <= mx;
                tmin[l-1][g] <= mn;
            end
    end
    wire signed [11:0] E15 = tmax[NTR-1][0], Emin15 = tmin[NTR-1][0];
    wire anynz15 = (E15 != -12'sd2048);

    // A_j = P_j << (s_j + ce_j + W - E): computed as ({P_j, W zeros} >> r_j)[W-1:0], r_j = E - s_j - ce_j
    logic [6:0]  r16 [M];
    logic        gap16;
    logic [41:0] P16 [M];
    logic [89:0] y17 [M];
    logic [2:0]  rl17 [M];
    logic [W-1:0] A18 [M];
    logic         tr18 [M];
    for (genvar j = 0; j < M; j++) begin : g_a
        logic [41:0] P_d; logic [6:0] s_d; logic nz_d;
        dly #(.W(42), .N(T_E - T_E1)) d_P (.clk(clk), .d(P12[j]), .q(P_d));
        dly #(.W(7),  .N(T_E - T_E1)) d_s (.clk(clk), .d(s12[j]), .q(s_d));
        dly #(.W(1),  .N(T_A1 - T_E1)) d_nz (.clk(clk), .d(nz12[j]), .q(nz_d));
        always_ff @(posedge clk) begin
            automatic logic signed [13:0] r = 14'(E15) - 14'(s_d) - 14'(cfg_ce[j]);
            r16[j] <= (r < 0) ? 7'd0 : (r > 127) ? 7'd127 : 7'(r);
            P16[j] <= P_d;
        end
        always_ff @(posedge clk) begin
            y17[j] <= {P16[j], 48'b0} >> {r16[j][6:3], 3'b000};
            rl17[j] <= r16[j][2:0];
        end
        always_ff @(posedge clk) begin
            automatic logic [W-1:0] a = W'(y17[j] >> rl17[j]);
            A18[j] <= a;
            tr18[j] <= nz_d && (a == 0);
        end
    end
    always_ff @(posedge clk) gap16 <= (16'(E15) - 16'(Emin15)) > 16'(W - 20) && anynz15;

    // truncation count
    logic [7:0] tc19;
    always_ff @(posedge clk) begin
        automatic logic [7:0] c = 0;
        for (int j = 0; j < M; j++) c += 8'(tr18[j]);
        tc19 <= c;
    end

    // inclusive prefix sums (Kogge-Stone), one level per stage
    // pre[l-1] holds level l (level 0 is A18)
    logic [AW-1:0] pre [LV][M];
    always_ff @(posedge clk) begin
        for (int l = 1; l <= LV; l++)
            for (int j = 0; j < M; j++) begin
                automatic logic [AW-1:0] a = (l == 1) ? AW'(A18[j]) : pre[l-2][j];
                automatic logic [AW-1:0] b = '0;
                if (j >= (1 << (l - 1))) b = (l == 1) ? AW'(A18[j - (1 << (l - 1))]) : pre[l-2][j - (1 << (l - 1))];
                pre[l-1][j] <= a + b;
            end
    end
    wire [AW-1:0] A0 = pre[LV-1][M-1];

    // ---- 1/A0, selection target, time shift ---------------------------------------------------
    logic [AW-1:0] A0n;
    logic [6:0]    n0;
    logic [62:0]   Xr;
    logic [47:0]   A0s;
    logic [4:0]    ssel;
    logic signed [12:0] sht;
    logic signed [11:0] E_d;
    dly #(.W(12), .N(T_N0 - T_E)) d_E (.clk(clk), .d(E15), .q(E_d));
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
        dly #(.W(AW), .N(T_TG - T_PRE)) d_p (.clk(clk), .d(pre[LV-1][j]), .q(pre_d[j]));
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
    logic [47:0] prod; logic [6:0] blp; logic signed [13:0] dd;
    always_ff @(posedge clk) begin
        prod <= lr[47:0];
        blp <= 7'(bitlen64({16'b0, lr[47:0]}));   // unsigned: a size cast of signed lr would sign-extend
        dd <= dsum_d;
    end
    logic [63:0] tau; logic big;
    always_ff @(posedge clk) begin
        if (dd >= 0) begin
            big <= (prod != 0) && (14'(blp) + dd >= 14'sd63);
            tau <= (dd > 63) ? 64'd0 : (64'(prod) << dd);
        end else begin
            automatic int s = (-dd > 49) ? 49 : int'(-dd);
            big <= 1'b0;
            tau <= ((64'(prod) >> (s - 1)) + 64'd1) >> 1;
        end
    end

`ifdef LANE_DEBUG
    logic [5:0] slot_dbg; dly #(.W(6), .N(T_TAU - T_RD)) d_sdbg (.clk(clk), .d(slot1), .q(slot_dbg));
    logic signed [11:0] E_dbg; dly #(.W(12), .N(T_TAU - T_E)) d_edbg (.clk(clk), .d(E15), .q(E_dbg));
    logic [AW-1:0] A0_dbg; dly #(.W(AW), .N(T_TAU - T_N0)) d_adbg (.clk(clk), .d(A0n), .q(A0_dbg));
    logic [6:0] n_dbg; dly #(.W(7), .N(T_TAU - T_N0)) d_ndbg (.clk(clk), .d(n0), .q(n_dbg));
    logic [47:0] L_dbg; dly #(.W(48), .N(T_TAU - T_L)) d_ldbg (.clk(clk), .d(Lval), .q(L_dbg));
    logic [34:0] R_dbg; dly #(.W(35), .N(T_TAU - T_RP)) d_rdbg (.clk(clk), .d(Rraw), .q(R_dbg));
    logic signed [12:0] sh_dbg; dly #(.W(13), .N(T_TAU - T_X)) d_shdbg (.clk(clk), .d(sht), .q(sh_dbg));
    int ndbg = 0;
    always_ff @(posedge clk) if (slot_dbg == 0 && ndbg < 2 && v1) begin
        $display("DBG E=%0d A0=%0d n=%0d L=%0d R=%0d sh=%0d tau=%0d big=%0d", E_dbg, A0_dbg, n_dbg, L_dbg, R_dbg, sh_dbg, tau, big);
        ndbg <= ndbg + 1;
    end
`endif

    // ---- end of the event: time, break decision, counts, RNG; write-back -------------------------
    logic [5:0] slot_sum, slot_brk, slot_wb;
    logic v_wb;
    dly #(.W(6), .N(T_TAU - T_RD)) d_sl1 (.clk(clk), .d(slot1), .q(slot_sum));   // read t in cycle T_TAU
    dly #(.W(6), .N(T_SUM - T_RD)) d_sl2 (.clk(clk), .d(slot1), .q(slot_brk));   // read x, rng in cycle T_SUM
    dly #(.W(6), .N(T_BRK - T_RD)) d_sl3 (.clk(clk), .d(slot1), .q(slot_wb));    // read stats in cycle T_BRK
    dly #(.W(1), .N(T_BRK - T_RD)) d_v   (.clk(clk), .d(v1), .q(v_wb));
    logic [63:0] tsum; logic big_s, stall_s;
    always_ff @(posedge clk) begin
        tsum <= t_mem[slot_sum] + tau;
        big_s <= big;
        stall_s <= (tau == 0);
    end
    logic [7:0] mu_d;
    dly #(.W(8), .N(T_SUM - T_MU)) d_mu (.clk(clk), .d(mu), .q(mu_d));
    logic brk, stall_b;
    logic [63:0] t_new;
    logic [N*CB-1:0] x_new;
    logic [7:0] negc, ovfc;
    logic [127:0] rng_new;
    always_ff @(posedge clk) begin
        automatic logic [N*CB-1:0] xo = x_mem[slot_brk];
        automatic logic [7:0] nn = 0, no = 0;
        brk <= big_s || (tsum >= cfg_tint);
        stall_b <= stall_s;
        t_new <= tsum;
        for (int i = 0; i < N; i++) begin
            automatic logic signed [CB+1:0] v = $signed({2'b00, xo[i*CB +: CB]}) + (CB+2)'(DELTA[int'(mu_d) * N + i]);
            x_new[i*CB +: CB] <= v[CB-1:0];
            if (v < 0) nn++;
            if (v > $signed((CB+2)'((1 << CB) - 1))) no++;
        end
        negc <= nn;
        ovfc <= no;
        rng_new <= xoro_next_state(xoro_next_state(rng_mem[slot_brk]));
    end
    logic anynz_wb, gap_wb; logic [7:0] tc_wb;
    dly #(.W(1), .N(T_BRK - T_E)) d_an (.clk(clk), .d(anynz15), .q(anynz_wb));
    dly #(.W(1), .N(T_BRK - T_R)) d_gp (.clk(clk), .d(gap16), .q(gap_wb));
    dly #(.W(8), .N(T_BRK - T_TC)) d_tc (.clk(clk), .d(tc19), .q(tc_wb));

    always_ff @(posedge clk) begin
        if (ld_we) begin
            x_mem[ld_slot] <= ld_x;
            rng_mem[ld_slot] <= ld_rng;
            t_mem[ld_slot] <= 0;
            st_mem[ld_slot] <= 0;
            done[ld_slot] <= 1'b0;
            absorbed_f[ld_slot] <= 1'b0;
        end else if (v_wb && !done[slot_wb]) begin
            automatic logic [167:0] so = st_mem[slot_wb];
            automatic logic [39:0] ev = so[39:0];
            automatic logic [31:0] stl = so[71:40], tr0 = so[103:72], gx = so[167:136];
            automatic logic [15:0] ng = so[119:104], ov = so[135:120];
            if (!anynz_wb) begin                         // absorbed: nothing else changes
                done[slot_wb] <= 1'b1;
                absorbed_f[slot_wb] <= 1'b1;
            end else begin
                tr0 = tr0 + 32'(tc_wb);
                gx = gx + 32'(gap_wb);
                if (brk) begin                           // t + tau >= T_end: stop, t unchanged
                    done[slot_wb] <= 1'b1;
                end else begin
                    ev = ev + 1;
                    stl = stl + 32'(stall_b);
                    ng = ng + 16'(negc);
                    ov = ov + 16'(ovfc);
                    x_mem[slot_wb] <= x_new;
                    t_mem[slot_wb] <= t_new;
                    rng_mem[slot_wb] <= rng_new;
                end
                st_mem[slot_wb] <= {gx, ov, ng, tr0, stl, ev};
            end
        end
    end
`ifdef LANE_DEBUG
    int nwb = 0;
    always_ff @(posedge clk) if (v_wb && nwb < 4 && slot_wb < 3) begin
        $display("WB slot=%0d brk=%0d big=%0d tsum=%0d tint=%0d anynz=%0d t_new=%0d done=%0d", slot_wb, brk, big_s, tsum, cfg_tint, anynz_wb, t_new, done[slot_wb]);
        nwb <= nwb + 1;
    end
`endif
endmodule

`default_nettype wire
