// Multi-lane top: L configurable lanes (lane_slice) behind one 32-bit register bus (map:
// ssa_regs.sv). Each lane can hold a different model of the package's size (M reactions,
// N species); SEL picks the lanes a command goes to, so a model can also be broadcast.
//
// Timing structure: the bus is registered, then broadcast to the slices through BP more register
// stages; each slice keeps its own staging copy, so only the 32-bit write data and 12-bit address
// cross the die. Readout returns one 32-bit word per read: each slice selects the word locally,
// and only an L:1 32-bit mux crosses lanes. A read returns after 5 + BP cycles (bus_rvalid).
module ssa_top
    import lane_model_pkg::*;
    import ssa_regs::*;
#(
    parameter int L = 4,               // lanes (<= 16)
    parameter int BP = 2               // broadcast register stages to the slices (>= 1)
) (
    input  wire         clk,
    input  wire         rst,
    input  wire         bus_we,
    input  wire         bus_re,
    input  wire  [11:0] bus_addr,
    input  wire  [31:0] bus_wdata,
    output logic [31:0] bus_rdata,
    output logic        bus_rvalid
);
    initial begin
        if (L < 1 || L > 16) $error("L = %0d: 1..16 lanes", L);
        if (BP < 1) $error("BP >= 1");
    end
    localparam int RD_WAIT = BP + 12;  // cycles from RDSEL until the slices' readout buffers hold it

    // ---- input register --------------------------------------------------------------------------
    logic we0, re0, rst0;
    logic [11:0] a0;
    logic [31:0] d0;
    always_ff @(posedge clk) begin
        we0 <= bus_we; re0 <= bus_re; a0 <= bus_addr; d0 <= bus_wdata; rst0 <= rst;
    end

    // ---- broadcast pipeline (BP stages) -----------------------------------------------------------
    logic        bwe [BP + 1];
    logic        bre [BP + 1];
    logic        brst [BP + 1];
    logic [11:0] ba  [BP + 1];
    logic [31:0] bd  [BP + 1];
    assign bwe[0] = we0; assign bre[0] = re0; assign ba[0] = a0; assign bd[0] = d0; assign brst[0] = rst0;
    for (genvar s = 1; s <= BP; s++) begin : g_bp
        always_ff @(posedge clk) begin
            bwe[s] <= bwe[s-1]; bre[s] <= bre[s-1]; ba[s] <= ba[s-1]; bd[s] <= bd[s-1]; brst[s] <= brst[s-1];
        end
    end

    // ---- lanes ------------------------------------------------------------------------------------
    logic [31:0] r_word [L];
    logic [L-1:0] l_done, l_idle, l_err;
    for (genvar l = 0; l < L; l++) begin : g_lane
        lane_slice #(.LANE(l)) u_slice (
            .clk, .rst(brst[BP]), .bi_we(bwe[BP]), .bi_addr(ba[BP]), .bi_wdata(bd[BP]),
            .r_word(r_word[l]), .done(l_done[l]), .idle(l_idle[l]), .err(l_err[l]));
    end

    // ---- global registers -------------------------------------------------------------------------
    logic [15:0] run_r, sel_r, done_r, idle_r;
    logic        err_r;
    logic [3:0]  rd_lane;
    logic [5:0]  rd_cnt;
    always_ff @(posedge clk) begin
        done_r <= 16'(l_done);
        idle_r <= 16'(l_idle);
        if (|l_err) err_r <= 1'b1;
        if (rd_cnt != 0) rd_cnt <= rd_cnt - 6'd1;
        if (we0) case (a0)
            A_RUN:   run_r <= d0[15:0];
            A_SEL:   sel_r <= d0[15:0];
            A_ERR:   if (d0[0]) err_r <= 1'b0;
            A_RDSEL: begin rd_lane <= d0[11:8]; rd_cnt <= 6'(RD_WAIT); end
            default: ;
        endcase
        if (rst0) begin
            run_r <= '0; sel_r <= '0; err_r <= 1'b0; rd_lane <= '0; rd_cnt <= '0;
        end
    end

    // ---- reads ------------------------------------------------------------------------------------
    // A read's address reaches the slices with the writes before it (ba[BP], cycle c), so it sees
    // every earlier write: the slice registers it (c + 1), its word (c + 2), the lane mux (c + 3).
    // Global words are decoded one stage behind the slices (ax, cycle c + 2) into g_word (c + 3): by
    // then the status a slice returns for an earlier write (err, two cycles after the write reached
    // it) has reached err_r. bus_rdata follows in c + 4, which is 5 + BP cycles after bus_re.
    logic [11:0] ax0, ax;
    logic        rex0, rex, g_re, g_isl;
    logic [31:0] g_word;
    always_ff @(posedge clk) begin
        ax0 <= ba[BP];
        rex0 <= bre[BP];
        ax <= ax0;
        rex <= rex0;
        g_re <= rex;
        g_isl <= ax >= A_LANE_LO && ax <= A_LANE_HI;
        case (ax)
            A_ID:    g_word <= ID_VALUE;
            A_GEOM:  g_word <= {8'(L), 8'(M), 8'(N), 8'(K_SLOTS)};
            A_GEOM2: g_word <= {16'b0, 8'(MC), 8'(CB)};
            A_RUN:   g_word <= 32'(run_r);
            A_DONE:  g_word <= 32'(done_r);
            A_IDLE:  g_word <= 32'(idle_r);
            A_SEL:   g_word <= 32'(sel_r);
            A_ERR:   g_word <= 32'(err_r);
            A_RDST:  g_word <= 32'(rd_cnt == 0);
            default: g_word <= '0;
        endcase
    end
    logic [31:0] lane_word;
    always_ff @(posedge clk) begin
        lane_word <= (rd_lane < L) ? r_word[rd_lane] : '0;
        bus_rvalid <= g_re;
        bus_rdata <= g_isl ? lane_word : g_word;
        if (rst0) bus_rvalid <= 1'b0;
    end
endmodule
