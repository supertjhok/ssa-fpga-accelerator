// One configurable lane with its own copy of the host interface: staging registers, the lane's
// model (rate constants, reaction types and reactants, time format), the command decoder and a
// readout word mux. Only a narrow bus (one 32-bit write or read address per cycle) reaches the slice,
// so the wide load and readout vectors stay next to their lane. Register map: ssa_regs.sv.
module lane_slice
    import lane_model_pkg::*;
    import ssa_regs::*;
#(
    parameter int LANE = 0
) (
    input  wire         clk,
    input  wire         rst,
    input  wire         bi_we,         // bus, as broadcast by ssa_top; registered here first, so each
    input  wire  [11:0] bi_addr,       // broadcast register drives one slice's input register and all
    input  wire  [31:0] bi_wdata,      // decoding is local
    output logic [31:0] r_word,        // readout word, two cycles after its address arrives
    output logic        done,          // registered status
    output logic        idle,
    output logic        err            // one-cycle pulse: a command found this lane busy
);
    localparam int NXW = (N * CB + 31) / 32;       // words of a count vector
    localparam int NDW = (N * 8 + 31) / 32;        // words of a stoichiometry row
    localparam int DRAIN = K_SLOTS;                // cycles after run falls until the pipeline is empty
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

    // ---- the lane's model and control ----------------------------------------------------------
    logic [MC-1:0]      c_r  [M];
    logic signed [9:0]  ce_r [M];
    logic [1:0]         rt_r [M];
    logic [7:0]         ra_r [M], rb_r [M];
    logic [6:0]         ft_r;
    logic [63:0]        tint_r;
    logic sel_me, run_me;
    logic ld_we, ld_dwe;
    logic [5:0] ld_slot, rd_slot;
    logic [7:0] ld_daddr;
    logic [6:0] dc;                                // drain counter

    wire is_cmd = b_we && b_addr == A_CMD && sel_me;
    wire [3:0] op = b_wdata[31:28];
    wire [7:0] idx = b_wdata[7:0];

    always_ff @(posedge clk) begin
        ld_we <= 1'b0;
        ld_dwe <= 1'b0;
        err <= 1'b0;
        if (b_we) begin
            if (b_addr >= A_STG_X && b_addr < A_STG_X + NXW)
                stg_x[(b_addr - A_STG_X) * 32 +: 32] <= b_wdata;
            if (b_addr >= A_STG_RNG && b_addr < A_STG_RNG + 4)
                stg_rng[(b_addr - A_STG_RNG) * 32 +: 32] <= b_wdata;
            if (b_addr >= A_STG_D && b_addr < A_STG_D + NDW)
                stg_d[(b_addr - A_STG_D) * 32 +: 32] <= b_wdata;
            case (b_addr)
                A_STG_C:  stg_c <= b_wdata;
                A_STG_RC: stg_rc <= b_wdata;
                A_STG_FT: stg_ft <= b_wdata[6:0];
                A_STG_TL: stg_t[31:0] <= b_wdata;
                A_STG_TH: stg_t[63:32] <= b_wdata;
                A_SEL:    sel_me <= b_wdata[LANE];
                A_RUN:    run_me <= b_wdata[LANE];
                A_RDSEL:  rd_slot <= b_wdata[5:0];
                default: ;
            endcase
        end
        if (is_cmd) begin
            if (!idle) err <= 1'b1;
            else case (op)
                OP_LOAD_SLOT:   begin ld_we <= 1'b1; ld_slot <= idx[5:0]; end
                OP_LOAD_STOICH: begin ld_dwe <= 1'b1; ld_daddr <= idx; end
                OP_SET_REACT:
                    for (int j = 0; j < M; j++)
                        if (idx == j) begin
                            c_r[j]  <= stg_c[MC-1:0];
                            ce_r[j] <= stg_c[MC+9:MC];
                            rt_r[j] <= stg_rc[1:0];
                            ra_r[j] <= stg_rc[9:2];
                            rb_r[j] <= stg_rc[17:10];
                        end
                OP_SET_TIME:    begin ft_r <= stg_ft; tint_r <= stg_t; end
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
            dc <= 7'(DRAIN);
            idle <= 1'b0;
        end
    end

    // ---- the lane ------------------------------------------------------------------------------
    logic [N*CB-1:0] rd_x;
    logic [63:0]     rd_t;
    logic [167:0]    rd_stats;
    logic            rd_done, rd_absorbed, all_done;

    lane_a u_lane (
        .clk, .run(run_me),
        .cfg_c(c_r), .cfg_ce(ce_r), .cfg_rt(rt_r), .cfg_ra(ra_r), .cfg_rb(rb_r),
        .cfg_ft(ft_r), .cfg_tint(tint_r),
        .ld_we, .ld_slot, .ld_x(stg_x[N*CB-1:0]), .ld_rng(stg_rng),
        .ld_dwe, .ld_daddr, .ld_ddata(stg_d[N*8-1:0]),
        .rd_slot, .rd_x, .rd_t, .rd_stats, .rd_done, .rd_absorbed, .all_done);

    // ---- readout word mux ----------------------------------------------------------------------
    wire [NXW*32-1:0] xw = (NXW*32)'(rd_x);
    wire [191:0]      sw = 192'(rd_stats);
    always_ff @(posedge clk) begin
        done <= all_done;
        if (b_addr >= A_RD_X && b_addr < A_RD_X + NXW) r_word <= xw[(b_addr - A_RD_X) * 32 +: 32];
        else if (b_addr == A_RD_T)                    r_word <= rd_t[31:0];
        else if (b_addr == A_RD_T + 1)                r_word <= rd_t[63:32];
        else if (b_addr >= A_RD_ST && b_addr < A_RD_ST + 6) r_word <= sw[(b_addr - A_RD_ST) * 32 +: 32];
        else if (b_addr == A_RD_FL)                   r_word <= {30'b0, rd_absorbed, rd_done};
        else                                          r_word <= '0;
    end
endmodule
