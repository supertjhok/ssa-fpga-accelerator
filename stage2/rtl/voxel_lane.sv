// Voxel-slot lane (docs/voxel_lane.md §4): lane_a with the diffusion unit, one lattice trajectory per lane,
// slot = voxel (K_SLOTS = the unit's voxels).
//
// lane_a runs in timeline mode: window 0 has length 0 and pauses, window 1 has length h, pauses and wraps
// to itself (cfg_wrap0 = 1); T_end is a multiple of h. Each slot's PAUSE record writes its counts into the
// unit. When every slot has paused (a barrier), the unit runs one half step D(h/2) at the first and the
// last barrier (Strang splitting) and two at the others; then a bulk RESUME loads every slot with its new
// counts at its next write-back. No ARM in the loop. Bit-exact with stage1/ssa_model/voxel.py.
//
// With vx_mode low this is lane_a (the unit idles; PAUSE records go out as before).
`default_nettype none

module voxel_lane
    import lane_model_pkg::*;
#(
    parameter int S = 4, C = 24, NT = 32,
    parameter int HM = (N < 4) ? N : 4                // the most species that may hop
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
    output logic             rec_valid,        // records; in voxel mode without the PAUSE records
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
    output logic [1:0]       rec_kind,         // 0 final, 1 grid, 2 pause
    output logic [15:0]      rec_k,            // grid index (final, grid) or the window that ended (pause)
    output logic             rd_paused,
    // ---- voxel mode ----
    input  wire              vx_mode,
    input  wire  [15:0]      cfg_nbar,         // barriers per trajectory (T_end / h + 1)
    input  wire  [N-1:0]     cfg_hop,          // species that hop
    input  wire  [4*N-1:0]   cfg_div,          // a division's thin passes: up to 4 species masks of <= HM (0: none)
    input  wire              wk_we,            // barrier kinds per window (only while idle): {bank2, bank1, div, nh[1:0]} for
    input  wire  [8:0]       wk_wa,            //   the barrier at the window's end: nh half steps (3: 1 at the
    input  wire  [8:0]       wk_wd,            //   first and the last barrier, else 2), then thin passes if div
    input  wire              nb_we, input wire [5:0] nb_wa, input wire [41:0] nb_wd,   // diffusion configuration
    input  wire              lm_we, input wire [10:0] lm_wa, input wire [6:0] lm_wd,    //   (diffuse_unit's ports)
    input  wire              sm_we, input wire [2:0] sm_wa, input wire [6:0] sm_wd,
    input  wire              tp_we, input wire [6:0] tp_wa, input wire [82:0] tp_wd,
    input  wire              ta_we, input wire [$clog2(NT)+8:0] ta_wa, input wire [32:0] ta_wd,
    input  wire              rl_we, input wire [10:0] rl_wa, input wire [127:0] rl_wd,
    input  wire  [10:0]      r_ra,  output logic [127:0] r_rd,
    output logic [15:0]      vx_bar,           // barriers done in this trajectory
    output logic [31:0]      vx_dcycles,       // diffusion cycles (barrier start to resume) in this trajectory
    output logic [31:0]      vx_draws,
    output logic             vx_err            // more species hop than HM: barriers resume without diffusing
);
    if (K_SLOTS > 64) begin : g_chk
        $error("voxel lane: at most 64 slots");
    end

    // ---- the lane -----------------------------------------------------------------------------
    logic             l_rec_valid;
    logic             ra_set = 1'b0, ra_busy;
    logic [5:0]       ra_slot;
    logic [N*CB-1:0]  d_x_rd;
    localparam logic [1:0] TM0 [M] = '{default: 2'd0};         // no rate tables
    localparam logic [7:0] RM0 [M] = '{default: 8'd0};
    lane_a u_lane (.*, .cfg_tab('0), .cfg_tm(TM0), .cfg_rm(RM0), .tw_we(1'b0), .tb_we(1'b0), .tb_j('0), .tb_a('0), .tb_d('0), .cfg_trigger('0), .cfg_ramp('0), .rec_valid(l_rec_valid), .ra_set(ra_set), .ra_x(d_x_rd), .ra_slot(ra_slot), .ra_busy(ra_busy));
    wire pause_rec = l_rec_valid && vx_mode && rec_kind == 2'd2;
    assign rec_valid = l_rec_valid && !pause_rec;

    // ---- the diffusion unit -------------------------------------------------------------------
    logic [2:0]  bank;
    logic        d_start = 1'b0, d_busy, d_done;
    logic [31:0] d_cycles, d_draws, d_normals;
    logic        thin = 1'b0;                               // a thin pass is running (or settling)
    logic [1:0]  pass;                                      // its mask
    wire  [N-1:0] d_mask = thin ? cfg_div[int'(pass) * N +: N] : cfg_hop;
    diffuse_unit #(.NV(K_SLOTS), .NS(N), .CB(CB), .S(S), .C(C), .NT(NT), .HM(HM)) u_diff (
        .clk(clk), .start(d_start), .busy(d_busy), .done(d_done), .cfg_hop(d_mask), .bank(bank), .thin(thin),
        .nb_we(nb_we), .nb_wa(nb_wa), .nb_wd(nb_wd), .lm_we(lm_we), .lm_wa(lm_wa), .lm_wd(lm_wd),
        .sm_we(sm_we), .sm_wa(sm_wa), .sm_wd(sm_wd), .tp_we(tp_we), .tp_wa(tp_wa), .tp_wd(tp_wd),
        .ta_we(ta_we), .ta_wa(ta_wa), .ta_wd(ta_wd),
        .xl_we(pause_rec), .xl_wa(rec_slot), .xl_wd(rec_x),            // a pausing slot's counts
        .x_ra(ra_slot), .x_rd(d_x_rd),                                // the resuming slot's new counts
        .rl_we(rl_we), .rl_wa(rl_wa), .rl_wd(rl_wd), .r_ra(r_ra), .r_rd(r_rd),
        .cycles(d_cycles), .draws(d_draws), .normals(d_normals), .hop_err(vx_err));

    // ---- barriers -----------------------------------------------------------------------------
    // WAIT: count PAUSE records; at K_SLOTS the barrier's kind (that of the window the slots paused at) says
    // what runs. DIFF: half steps. SETT: the thin pass's mask settles (the unit registers its job list).
    // THIN: one pass per nonzero mask. Then the bulk RESUME.
    typedef enum logic [2:0] {WAIT, DIFF, SETT, THIN, RES} vx_t;
    vx_t         vs = WAIT;
    logic [6:0]  npause = '0;
    logic [1:0]  nh;
    logic        bar_cnt;                                   // counting this barrier's cycles
    logic        dv;                                        // this barrier divides
    logic [1:0]  sc;
    logic [8:0]  wk [512];                                  // barrier kinds; written through registers
    initial for (int w = 0; w < 512; w++) wk[w] = 9'd3;   // default: the half-step rule, no division
    logic        wk_we_r = 1'b0;
    logic [8:0]  wk_wa_r;
    logic [8:0]  wk_wd_r, wkr;
    always_ff @(posedge clk) begin
        wk_we_r <= wk_we; wk_wa_r <= wk_wa; wk_wd_r <= wk_wd;
        if (wk_we_r) wk[wk_wa_r] <= wk_wd_r;
        if (pause_rec) wkr <= wk[rec_k[8:0]];               // every slot pauses at the same window
    end
    wire [1:0] nh_auto = (vx_bar == 16'd0 || vx_bar == cfg_nbar - 16'd1) ? 2'd1 : 2'd2;
    wire [1:0] nh_bar  = (wkr[1:0] == 2'd3) ? nh_auto : wkr[1:0];
    always_ff @(posedge clk) begin
        d_start <= 1'b0;
        ra_set <= 1'b0;
        if (bar_cnt) vx_dcycles <= vx_dcycles + 32'd1;
        if (ld_we) begin                                    // a new trajectory: slots are being loaded
            vs <= WAIT; npause <= '0; vx_bar <= '0; vx_dcycles <= '0; vx_draws <= '0; bar_cnt <= 1'b0;
        end else begin
            if (pause_rec) npause <= npause + 7'd1;
            case (vs)
                WAIT: if (npause == 7'(K_SLOTS)) begin
                    npause <= pause_rec ? 7'd1 : 7'd0;
                    nh <= nh_bar;
                    bank <= wkr[5:3];
                    dv <= wkr[2];
                    pass <= '0; sc <= '0;
                    bar_cnt <= 1'b1;
                    if (vx_err) begin ra_set <= 1'b1; vs <= RES; end      // resume with the counts unchanged
                    else if (nh_bar != 2'd0) begin d_start <= 1'b1; vs <= DIFF; end
                    else if (wkr[2] && cfg_div[N-1:0] != '0) begin thin <= 1'b1; vs <= SETT; end
                    else begin ra_set <= 1'b1; vs <= RES; end
                end
                DIFF: if (d_done) begin
                    vx_draws <= vx_draws + d_draws;
                    if (nh == 2'd2) begin bank <= wkr[8:6]; nh <= 2'd1; d_start <= 1'b1; end
                    else if (dv && cfg_div[N-1:0] != '0) begin thin <= 1'b1; vs <= SETT; end
                    else begin ra_set <= 1'b1; vs <= RES; end
                end
                SETT: begin
                    sc <= sc + 2'd1;
                    if (sc == 2'd3) begin d_start <= 1'b1; vs <= THIN; end
                end
                THIN: if (d_done) begin
                    vx_draws <= vx_draws + d_draws;
                    sc <= '0;
                    if (pass != 2'd3 && cfg_div[(int'(pass) + 1) * N +: N] != '0) begin pass <= pass + 2'd1; vs <= SETT; end
                    else begin thin <= 1'b0; ra_set <= 1'b1; vs <= RES; end
                end
                RES: if (!ra_set && !ra_busy) begin
                    vx_bar <= vx_bar + 16'd1;
                    bar_cnt <= 1'b0;
                    vs <= WAIT;
                end
                default: vs <= WAIT;
            endcase
        end
    end
`ifdef VXDBG
    vx_t vs_q = WAIT;
    always @(posedge clk) begin
        vs_q <= vs;
        if (vs != vs_q || d_done)
            $display("VX %0t: vs %0d bar %0d wkr %b nh %0d dv %0d pass %0d thin %0d d_done %0d npause %0d", $time, vs, vx_bar,
                     wkr, nh, dv, pass, thin, d_done, npause);
    end
`endif
endmodule
`default_nettype wire
