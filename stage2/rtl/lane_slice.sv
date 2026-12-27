// One configurable lane with its own copy of the host interface: staging registers, the lane's
// model (rate constants, reaction types and reactants, time format), the command decoder and a
// readout word mux. With VOXEL set the lane is a voxel-slot lane (voxel_lane.sv: lane_a with the
// diffusion unit; docs/voxel_lane.md), with commands for the unit's tables. Only a narrow bus (one 32-bit write or read address per cycle) reaches the slice,
// so the wide load and readout vectors stay next to their lane. Register map: ssa_regs.sv.
module lane_slice
    import lane_model_pkg::*;
    import ssa_regs::*;
#(
    parameter int LANE = 0,
    parameter int NFT = 0,                         // reactions with a rate table (lane_a; not on voxel lanes)
    parameter bit VOXEL = 0,                       // a voxel-slot lane
    parameter int VS = 4, VC = 24, VNT = 32        //   its diffusion unit: samplers, contexts, alias tables
) (
    input  wire         clk,
    input  wire         rst,
    input  wire         bi_we,         // bus, as broadcast by ssa_top; registered here first, so each
    input  wire  [11:0] bi_addr,       // broadcast register drives one slice's input register and all
    input  wire  [31:0] bi_wdata,      // decoding is local
    output logic [31:0] r_word,        // readout word, two cycles after its address arrives
    output logic        done,          // registered status
    output logic        idle,
    output logic        err,           // one-cycle pulse: a command found this lane busy
    // record DMA (ssa_top's record mux): beat dma_idx of the head record two cycles after dma_idx,
    // head valid and FIFO-empty status (registered), and a pop of the head record
    input  wire  [3:0]  dma_idx,
    input  wire         dma_pop,
    output logic [63:0] dma_beat,
    output logic        head_vo,
    output logic        empty,
    output logic        rsp                // a RESUME is pending (registered)
);
    localparam int NXW = (N * CB + 31) / 32;       // words of a count vector
    localparam int NDW = (N * 8 + 31) / 32;        // words of a stoichiometry row
    localparam int DRAIN = K_SLOTS;                // cycles after run falls until the pipeline is empty
    localparam int RW = 1 + NXW + 2 + 6;           // record words: header, counts, time, statistics
    localparam int FD = 512;                       // record FIFO depth
    localparam int FAW = $clog2(FD);
    localparam int NB = (RW + 1) / 2;              // 64-bit beats of a record
    initial begin
        if (!CONFIG) $error("lane_slice needs a configurable lane (CONFIG = 1)");
        if (NXW > 16 || NDW > 8) $error("N = %0d too large for the staging windows", N);
        if (MC + 10 > 32) $error("MC = %0d: STG_C holds MC + 10 bits", MC);
    end

    // dont_touch: synthesis would otherwise merge these with the identical registers of the other
    // slices (and ssa_top's ax0), giving back the one high-fanout register this stage removes
    (* dont_touch = "true" *) logic        b_we;
    (* dont_touch = "true" *) logic [11:0] b_addr;
    (* dont_touch = "true" *) logic [31:0] b_wdata;
    always_ff @(posedge clk) begin
        b_we <= bi_we; b_addr <= bi_addr; b_wdata <= bi_wdata;
    end

    // ---- staging -------------------------------------------------------------------------------
    logic [NXW*32-1:0] stg_x;
    logic [127:0]      stg_rng;
    logic [NDW*32-1:0] stg_d;
    logic [31:0]       stg_c, stg_rc;
    logic [6:0]        stg_ft;
    logic [63:0]       stg_t;
    logic [31:0]       stg_n;
    logic [8:0]        stg_w;
    logic [31:0]       stg_wrap;
    logic [63:0]       stg_dw, stg_g0, stg_dg;
    logic [1:0]        stg_wf;
    logic [22:0]       stg_gn;
    logic [127:0]      stg_v;                      // voxel lanes: one diffusion table entry

    // ---- the lane's model and control ----------------------------------------------------------
    logic [MC-1:0]      c_r  [M];
    logic signed [9:0]  ce_r [M];
    logic [1:0]         rt_r [M];
    logic [7:0]         ra_r [M], rb_r [M];
    logic [M-1:0]       tab_r;
    logic [1:0]         tm_r [M];                  // what multiplies the table's value, and the species of mode 1
    logic [7:0]         rm_r [M];
    logic               tw_we;                     // rate-table weights of window STG_W
    logic               tb_we;                     // rate-table entry write
    logic [3:0]         tb_j;
    logic [9:0]         tb_a;
    logic [6:0]         ft_r;
    logic [63:0]        tint_r;
    logic sel_me, run_me;
    logic ld_we, ld_dwe, ld_keep;
    logic [5:0] ld_slot, rd_slot;
    logic [7:0] ld_daddr;
    logic [6:0] dc;                                // drain counter
    logic [N*CB-1:0] rf_x0;
    logic rf_mode, rf_set, pop_me;
    // timeline mode
    logic tl_r, ct_we, dt_we, rs_req, rs_ld, rs_busy;
    logic [63:0] g0_r, dg_r;
    logic [15:0] gn_r;
    logic [8:0]  wrap_r;
    logic [22:0] trigger_r;
    logic [6:0]  ramp_r;
    logic [7:0]  ct_j;
    logic [5:0]  rs_slot;
    // voxel lanes: the unit's configuration writes (one per VX_CFG), mode, hop mask, barriers, readback
    logic        vw_we;
    logic [2:0]  vw_tgt;
    logic [13:0] vw_wa;
    logic        vx_r;
    logic [N-1:0] hop_r;
    logic [4*N-1:0] div_r;
    logic [15:0] nbar_r;
    logic [10:0] vra_r;

    wire is_cmd = b_we && b_addr == A_CMD && sel_me;
    wire [3:0] op = b_wdata[31:28];
    wire [7:0] idx = b_wdata[7:0];

    always_ff @(posedge clk) begin
        ld_we <= 1'b0;
        ld_dwe <= 1'b0;
        rf_set <= 1'b0;
        pop_me <= 1'b0;
        err <= 1'b0;
        ct_we <= 1'b0;
        dt_we <= 1'b0;
        tb_we <= 1'b0;
        tw_we <= 1'b0;
        rs_req <= 1'b0;
        vw_we <= 1'b0;
        // set in the cycle the command is taken (as err), so a read of RSP right after it sees it
        rsp <= rs_busy || rs_req || (is_cmd && op == OP_RESUME);
        if (b_we) begin
            if (b_addr >= A_STG_X && b_addr < A_STG_X + NXW)
                stg_x[(b_addr - A_STG_X) * 32 +: 32] <= b_wdata;
            if (b_addr >= A_STG_RNG && b_addr < A_STG_RNG + 4)
                stg_rng[(b_addr - A_STG_RNG) * 32 +: 32] <= b_wdata;
            if (b_addr >= A_STG_V && b_addr < A_STG_V + 4)
                stg_v[(b_addr - A_STG_V) * 32 +: 32] <= b_wdata;
            if (b_addr >= A_STG_D && b_addr < A_STG_D + NDW)
                stg_d[(b_addr - A_STG_D) * 32 +: 32] <= b_wdata;
            case (b_addr)
                A_STG_C:  stg_c <= b_wdata;
                A_STG_RC: stg_rc <= b_wdata;
                A_STG_FT: stg_ft <= b_wdata[6:0];
                A_STG_TL: stg_t[31:0] <= b_wdata;
                A_STG_TH: stg_t[63:32] <= b_wdata;
                A_STG_N:  stg_n <= b_wdata;
                A_STG_W:  stg_w <= b_wdata[8:0];
                A_STG_DL: stg_dw[31:0] <= b_wdata;
                A_STG_DH: stg_dw[63:32] <= b_wdata;
                A_STG_WF: stg_wf <= b_wdata[1:0];
                A_STG_GL: stg_g0[31:0] <= b_wdata;
                A_STG_GH: stg_g0[63:32] <= b_wdata;
                A_STG_DGL: stg_dg[31:0] <= b_wdata;
                A_STG_DGH: stg_dg[63:32] <= b_wdata;
                A_STG_GN: stg_gn <= b_wdata[22:0];
                A_STG_WRAP: stg_wrap <= b_wdata;
                A_REC_POP: pop_me <= b_wdata[7:0] == 8'(LANE);
                A_SEL:    sel_me <= b_wdata[LANE];
                A_RUN:    run_me <= b_wdata[LANE];
                A_RDSEL:  rd_slot <= b_wdata[5:0];
                A_VX_RA:  vra_r <= b_wdata[10:0];
                default: ;
            endcase
        end
        if (is_cmd && op == OP_RESUME) begin               // allowed while running
            if (rs_busy || rs_req) err <= 1'b1;
            else begin rs_req <= 1'b1; rs_slot <= idx[5:0]; rs_ld <= b_wdata[8]; end
        end else if (is_cmd) begin
            if (!idle) err <= 1'b1;
            else case (op)
                OP_LOAD_SLOT:   begin ld_we <= 1'b1; ld_slot <= idx[5:0]; ld_keep <= b_wdata[8]; end
                OP_LOAD_STOICH: begin ld_dwe <= 1'b1; ld_daddr <= idx; end
                OP_SET_REACT: begin
                    ct_we <= 1'b1; ct_j <= idx;               // window STG_W (CONFIG lanes read these)
                    for (int j = 0; j < M; j++)
                        if (idx == j) begin
                            c_r[j]  <= stg_c[MC-1:0];
                            ce_r[j] <= stg_c[MC+9:MC];
                            rt_r[j] <= stg_rc[1:0];
                            ra_r[j] <= stg_rc[9:2];
                            rb_r[j] <= stg_rc[17:10];
                            tab_r[j] <= stg_rc[18];
                            rm_r[j] <= stg_rc[26:19];
                            tm_r[j] <= stg_rc[28:27];
                        end
                end
                OP_SET_TIME:    begin ft_r <= stg_ft; tint_r <= stg_t; end
                OP_SET_X0:      rf_x0 <= stg_x[N*CB-1:0];
                OP_SET_REFILL:  rf_set <= 1'b1;
                OP_SET_MODE:    begin rf_mode <= idx[0]; tl_r <= idx[1]; end
                OP_SET_WIN:     dt_we <= 1'b1;
                OP_SET_GRID:    begin
                    g0_r <= stg_g0; dg_r <= stg_dg;
                    {ramp_r, gn_r} <= stg_gn;
                    {trigger_r, wrap_r} <= stg_wrap;
                end
                OP_SET_TWT:     begin tw_we <= 1'b1; tb_j <= b_wdata[27:24]; end
                OP_SET_TAB:     begin tb_we <= 1'b1; tb_j <= b_wdata[27:24]; tb_a <= b_wdata[9:0]; end
                OP_VX_CFG:      begin vw_we <= 1'b1; vw_tgt <= b_wdata[26:24]; vw_wa <= b_wdata[13:0]; end
                OP_VX_SET:      begin
                    vx_r <= idx[0]; hop_r <= stg_v[N-1:0]; nbar_r <= stg_v[47:32];
                    for (int k = 0; k < 4; k++) div_r[k * N +: N] <= stg_v[64 + 16 * k +: N];
                end
                default: ;
            endcase
        end
        // drain: idle once run has been low for DRAIN cycles
        if (run_me) dc <= '0;
        else if (dc != 7'(DRAIN)) dc <= dc + 7'd1;
        idle <= !run_me && dc == 7'(DRAIN);
        if (rst) begin
            sel_me <= 1'b0;
            run_me <= 1'b0;
            rf_mode <= 1'b0;
            tl_r <= 1'b0;
            vx_r <= 1'b0;
            stg_w <= '0;
            dc <= 7'(DRAIN);
            idle <= 1'b0;
        end
    end

    // ---- the lane ------------------------------------------------------------------------------
    logic [N*CB-1:0] rd_x;
    logic [63:0]     rd_t;
    logic [167:0]    rd_stats;
    logic            rd_done, rd_absorbed, all_done;
    logic [31:0]     rf_left;
    logic            rec_valid, rec_absorbed, rd_paused;
    logic [5:0]      rec_slot;
    logic [1:0]      rec_kind;
    logic [15:0]     rec_k;
    logic [N*CB-1:0] rec_x;
    logic [63:0]     rec_t;
    logic [167:0]    rec_stats;
    logic            gate;

    logic [15:0]     vx_bar;
    logic [31:0]     vx_dcycles, vx_draws;
    logic            vx_err;
    logic [127:0]    vr_rd, vr_q;
    if (VOXEL) begin : g_vx
        localparam int TAW = $clog2(VNT) + 9;
        voxel_lane #(.S(VS), .C(VC), .NT(VNT)) u_lane (
            .clk, .run(run_me), .gate, .rf_mode, .rf_x0, .rf_set, .rf_n(stg_n), .rf_left,
            .rec_valid, .rec_slot, .rec_absorbed, .rec_x, .rec_t, .rec_stats,
            .cfg_c(c_r), .cfg_ce(ce_r), .cfg_rt(rt_r), .cfg_ra(ra_r), .cfg_rb(rb_r),
            .cfg_ft(ft_r), .cfg_tint(tint_r),
            .ld_we, .ld_slot, .ld_x(stg_x[N*CB-1:0]), .ld_rng(stg_rng), .ld_keep,
            .ld_dwe, .ld_daddr, .ld_ddata(stg_d[N*8-1:0]),
            .rd_slot, .rd_x, .rd_t, .rd_stats, .rd_done, .rd_absorbed, .all_done,
            .tl_mode(tl_r), .cfg_g0(g0_r), .cfg_dg(dg_r), .cfg_gn(gn_r), .cfg_wrap0(wrap_r),
            .ct_we, .ct_wa(stg_w), .ct_j, .ct_d(stg_c[MC+9:0]), .dt_we, .dt_wa(stg_w), .dt_d({stg_wf, stg_dw}),
            .rs_req, .rs_slot, .rs_ld, .rs_x(stg_x[N*CB-1:0]), .rs_busy, .rec_kind, .rec_k, .rd_paused,
            .vx_mode(vx_r), .cfg_nbar(nbar_r), .cfg_hop(hop_r), .cfg_div(div_r),
            .wk_we(vw_we && vw_tgt == 3'd6), .wk_wa(vw_wa[8:0]), .wk_wd(stg_v[8:0]),
            .nb_we(vw_we && vw_tgt == 3'd0), .nb_wa(vw_wa[5:0]), .nb_wd(stg_v[41:0]),
            .lm_we(vw_we && vw_tgt == 3'd1), .lm_wa(vw_wa[10:0]), .lm_wd(stg_v[6:0]),
            .sm_we(vw_we && vw_tgt == 3'd2), .sm_wa(vw_wa[2:0]), .sm_wd(stg_v[6:0]),
            .tp_we(vw_we && vw_tgt == 3'd3), .tp_wa(vw_wa[6:0]), .tp_wd(stg_v[82:0]),
            .ta_we(vw_we && vw_tgt == 3'd4), .ta_wa(vw_wa[TAW-1:0]), .ta_wd(stg_v[32:0]),
            .rl_we(vw_we && vw_tgt == 3'd5), .rl_wa(vw_wa[10:0]), .rl_wd(stg_v),
            .r_ra(vra_r), .r_rd(vr_rd), .vx_bar, .vx_dcycles, .vx_draws, .vx_err);
    end else begin : g_lane
        lane_a #(.NFT(NFT)) u_lane (
            .cfg_tab(tab_r), .cfg_tm(tm_r), .cfg_rm(rm_r), .tw_we, .tb_we, .tb_j, .tb_a, .tb_d(72'(stg_d)),
            .cfg_trigger(trigger_r), .cfg_ramp(ramp_r),
            .clk, .run(run_me), .gate, .rf_mode, .rf_x0, .rf_set, .rf_n(stg_n), .rf_left,
            .rec_valid, .rec_slot, .rec_absorbed, .rec_x, .rec_t, .rec_stats,
            .cfg_c(c_r), .cfg_ce(ce_r), .cfg_rt(rt_r), .cfg_ra(ra_r), .cfg_rb(rb_r),
            .cfg_ft(ft_r), .cfg_tint(tint_r),
            .ld_we, .ld_slot, .ld_x(stg_x[N*CB-1:0]), .ld_rng(stg_rng), .ld_keep,
            .ld_dwe, .ld_daddr, .ld_ddata(stg_d[N*8-1:0]),
            .rd_slot, .rd_x, .rd_t, .rd_stats, .rd_done, .rd_absorbed, .all_done,
            .tl_mode(tl_r), .cfg_g0(g0_r), .cfg_dg(dg_r), .cfg_gn(gn_r), .cfg_wrap0(wrap_r),
            .ct_we, .ct_wa(stg_w), .ct_j, .ct_d(stg_c[MC+9:0]), .dt_we, .dt_wa(stg_w), .dt_d({stg_wf, stg_dw}),
            .rs_req, .rs_slot, .rs_ld, .rs_x(stg_x[N*CB-1:0]), .rs_busy, .ra_set(1'b0), .ra_x('0), .ra_slot(), .ra_busy(), .rec_kind, .rec_k, .rd_paused);
        assign {vx_bar, vx_dcycles, vx_draws, vx_err, vr_rd} = '0;
    end

    // ---- record FIFO (block RAM) with a head register ---------------------------------------------
    // The head is fetched two cycles after it becomes available; REC_CNT reads 0 until it is in
    // place, so a host that waits for REC_CNT > 0 always reads a whole, current head record.
    // Issue pauses (gate) while the FIFO could not take one record per slot in flight.
    logic [3:0] dma_idx_r;
    logic       dma_pop_r;
    (* ram_style = "block" *) logic [RW*32-1:0] fmem [FD];
    logic [FAW-1:0] wp, rp;
    logic [FAW:0]   nmem;                          // records in fmem not yet fetched
    logic [RW*32-1:0] fq, head;
    logic fetch, fetch_d, head_v;
    wire [RW*32-1:0] rec_w = {192'(rec_stats), rec_t, (NXW*32)'(rec_x), rec_k, 5'b0, rec_kind, rec_absorbed, 2'b0, rec_slot};
    assign fetch = !head_v && !fetch_d && nmem != 0;
    always_ff @(posedge clk) begin
        if (rec_valid) begin
            fmem[wp] <= rec_w;
            wp <= wp + 1'b1;
        end
        if (fetch) begin
            fq <= fmem[rp];
            rp <= rp + 1'b1;
        end
        nmem <= nmem + (FAW+1)'(rec_valid) - (FAW+1)'(fetch);
        fetch_d <= fetch;
        if (fetch_d) begin
            head <= fq;
            head_v <= 1'b1;
        end else if (pop_me || dma_pop_r) head_v <= 1'b0;
        gate <= nmem < (FAW+1)'(FD - K_SLOTS - 16);
        if (rst) begin
            wp <= '0; rp <= '0; nmem <= '0; fetch_d <= 1'b0; head_v <= 1'b0; gate <= 1'b1;
        end
    end
    wire [31:0] rec_cnt = head_v ? 32'(nmem) + 32'd1 : 32'd0;

    // ---- record DMA port -------------------------------------------------------------------------
    wire  [NB*64-1:0] head_b = (NB*64)'(head);
    always_ff @(posedge clk) begin
        dma_idx_r <= dma_idx;
        dma_pop_r <= dma_pop;
        dma_beat <= head_b[dma_idx_r * 64 +: 64];
        head_vo <= head_v && !dma_pop_r;
        empty <= !head_v && nmem == 0 && !rec_valid && !fetch && !fetch_d;
        if (rst) dma_pop_r <= 1'b0;
    end

    // ---- readout word mux ----------------------------------------------------------------------
    wire [NXW*32-1:0] xw = (NXW*32)'(rd_x);
    wire [191:0]      sw = 192'(rd_stats);
    always_ff @(posedge clk) begin
        vr_q <= vr_rd;
        // done once every record has settled where REC_CNT counts it: a host that reads DONE and
        // then REC_CNT == 0 has seen the lane's last record
        done <= all_done && !rec_valid && !fetch && !fetch_d && (head_v || nmem == 0);
        if (b_addr >= A_RD_X && b_addr < A_RD_X + NXW) r_word <= xw[(b_addr - A_RD_X) * 32 +: 32];
        else if (b_addr == A_RD_T)                    r_word <= rd_t[31:0];
        else if (b_addr == A_RD_T + 1)                r_word <= rd_t[63:32];
        else if (b_addr >= A_RD_ST && b_addr < A_RD_ST + 6) r_word <= sw[(b_addr - A_RD_ST) * 32 +: 32];
        else if (b_addr == A_RD_FL)                   r_word <= {29'b0, rd_paused, rd_absorbed, rd_done};
        else if (b_addr == A_REC_CNT)                 r_word <= rec_cnt;
        else if (b_addr == A_RF_LEFT)                 r_word <= rf_left;
        else if (b_addr >= A_REC && b_addr < A_REC + RW) r_word <= head[(b_addr - A_REC) * 32 +: 32];
        else if (b_addr == A_VX_ST)                   r_word <= {15'b0, vx_err, vx_bar};
        else if (b_addr == A_VX_DCYC)                 r_word <= vx_dcycles;
        else if (b_addr == A_VX_DRAWS)                r_word <= vx_draws;
        else if (b_addr >= A_VX_R && b_addr < A_VX_R + 4) r_word <= vr_q[(b_addr - A_VX_R) * 32 +: 32];
        else                                          r_word <= '0;
    end
endmodule
