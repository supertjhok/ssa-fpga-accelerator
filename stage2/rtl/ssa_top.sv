// Multi-lane top: L configurable lanes (lane_slice) behind one 32-bit register bus (map:
// ssa_regs.sv). Each lane can hold a different model of the package's size (M reactions,
// N species); SEL picks the lanes a command goes to, so a model can also be broadcast.
//
// Timing structure: the bus is registered, then broadcast to the slices through BP more register
// stages; each slice keeps its own staging copy, so only the 32-bit write data and 12-bit address
// cross the die. Readout returns one 32-bit word per read: each slice selects the word locally,
// and only an L:1 32-bit mux crosses lanes. A read returns after 5 + BP cycles (bus_rvalid).
//
// Record DMA (DMA_CTL.0): a record mux takes the lanes' head records round robin, one 64-bit beat
// per cycle (each slice selects the beat locally; an L:1 64-bit mux crosses lanes), tags word 0
// with the lane, and feeds rec_dma, which writes them to a ring in memory over AXI4.
module ssa_top
    import lane_model_pkg::*;
    import ssa_regs::*;
#(
    parameter int L = 4,               // lanes (<= 16)
    parameter int BP = 2,              // broadcast register stages to the slices (>= 1)
    parameter int NFT = 0,             // reactions per direct lane that can read a rate table
    parameter logic [15:0] VXMASK = '0, // lanes built as voxel-slot lanes (voxel_lane.sv)
    parameter int VS = 4, VC = 24, VNT = 32   // their diffusion units: samplers, contexts, alias tables
) (
    input  wire         clk,
    input  wire         rst,
    input  wire         bus_we,
    input  wire         bus_re,
    input  wire  [11:0] bus_addr,
    input  wire  [31:0] bus_wdata,
    output logic [31:0] bus_rdata,
    output logic        bus_rvalid,
    // record DMA: AXI4 write master
    output logic [31:0] m_awaddr,
    output logic [7:0]  m_awlen,
    output logic [2:0]  m_awsize,
    output logic [1:0]  m_awburst,
    output logic [3:0]  m_awcache,
    output logic [2:0]  m_awprot,
    output logic        m_awvalid,
    input  wire         m_awready,
    output logic [63:0] m_wdata,
    output logic [7:0]  m_wstrb,
    output logic        m_wlast,
    output logic        m_wvalid,
    input  wire         m_wready,
    input  wire  [1:0]  m_bresp,
    input  wire         m_bvalid,
    output logic        m_bready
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
    localparam int NXW = (N * CB + 31) / 32;
    localparam int RW = 1 + NXW + 2 + 6;           // record words (lane_slice)
    localparam int NB = (RW + 1) / 2;              // record beats
    logic [31:0] r_word [L];
    logic [L-1:0] l_done, l_idle, l_err, l_headv, l_empty, l_rsp;
    logic [63:0]  l_beat [L];
    logic [3:0]   dma_idx;
    logic [L-1:0] dma_pop;
    for (genvar l = 0; l < L; l++) begin : g_lane
        lane_slice #(.LANE(l), .NFT(NFT), .VOXEL(VXMASK[l]), .VS(VS), .VC(VC), .VNT(VNT)) u_slice (
            .clk, .rst(brst[BP]), .bi_we(bwe[BP]), .bi_addr(ba[BP]), .bi_wdata(bd[BP]),
            .r_word(r_word[l]), .done(l_done[l]), .idle(l_idle[l]), .err(l_err[l]),
            .dma_idx, .dma_pop(dma_pop[l]), .dma_beat(l_beat[l]), .head_vo(l_headv[l]), .empty(l_empty[l]),
            .rsp(l_rsp[l]));
    end

    // ---- record mux -------------------------------------------------------------------------------
    // Issue (cycle c): beat index to the slices (dma_idx, c + 1), the slice's beat register (c + 3),
    // the lane mux (mx_beat, c + 4), pushed into rec_dma. After a record's last beat the lane is
    // popped and skipped for COOL cycles, until its head-valid status has caught up.
    localparam int COOL = 6;
    logic        dma_en, dma_clr;
    logic [31:0] dma_base, dma_rd, dma_wr, dma_nrec;
    logic [4:0]  dma_log2;
    logic        dma_idle_w, mx_idle;
    logic [15:0] dma_free;
    logic        mx_busy;
    logic [3:0]  mx_lane, mx_b, mx_last;
    logic [2:0]  cool [L];
    logic        tg_v [5];                          // issue tag pipeline: valid, lane, first beat
    logic [3:0]  tg_l [5];
    logic        tg_f [5];
    logic [63:0] mx_beat;
    logic        mx_bv;
    logic [L-1:0] l_ready;
    logic [3:0]  pick;
    logic        pick_v;
    int li;
    always_comb begin
        for (int l = 0; l < L; l++) l_ready[l] = l_headv[l] && cool[l] == 0;
        pick = mx_last; pick_v = 1'b0; li = 0;
        for (int k = 1; k <= L; k++) begin
            li = (int'(mx_last) + k) % L;
            if (!pick_v && l_ready[li]) begin pick = 4'(li); pick_v = 1'b1; end
        end
    end
    always_ff @(posedge clk) begin
        dma_pop <= '0;
        tg_v[0] <= 1'b0;
        for (int l = 0; l < L; l++) if (cool[l] != 0) cool[l] <= cool[l] - 3'd1;
        if (mx_busy) begin
            dma_idx <= mx_b;
            tg_v[0] <= 1'b1; tg_l[0] <= mx_lane; tg_f[0] <= mx_b == 0;
            if (mx_b == 4'(NB - 1)) begin
                mx_busy <= 1'b0;
                dma_pop[mx_lane] <= 1'b1;
                cool[mx_lane] <= 3'(COOL);
                dma_nrec <= dma_nrec + 32'd1;
            end
            mx_b <= mx_b + 4'd1;
        end else if (dma_en && pick_v && dma_free >= 16'(2 * NB + 8)) begin
            mx_busy <= 1'b1;
            mx_lane <= pick;
            mx_last <= pick;
            mx_b <= '0;
        end
        for (int k = 1; k < 5; k++) begin
            tg_v[k] <= tg_v[k-1]; tg_l[k] <= tg_l[k-1]; tg_f[k] <= tg_f[k-1];
        end
        // tg stage 3 lines up with the slices' beat registers
        mx_beat <= l_beat[tg_l[2]];
        if (tg_f[2]) mx_beat[15:12] <= tg_l[2];
        mx_bv <= tg_v[2];
        mx_idle <= !mx_busy && !tg_v[0] && !tg_v[1] && !tg_v[2] && !mx_bv && &l_empty;
        if (rst0 || dma_clr) begin
            mx_busy <= 1'b0; mx_last <= '0; dma_nrec <= '0;
            for (int l = 0; l < L; l++) cool[l] <= '0;
        end
    end

    rec_dma u_dma (
        .clk, .rst(rst0), .en(dma_en), .clr(dma_clr), .base(dma_base), .log2(dma_log2), .rd_ptr(dma_rd),
        .wr_ptr(dma_wr), .idle(dma_idle_w), .free(dma_free), .in_valid(mx_bv), .in_data(mx_beat),
        .m_awaddr, .m_awlen, .m_awsize, .m_awburst, .m_awcache, .m_awprot, .m_awvalid, .m_awready,
        .m_wdata, .m_wstrb, .m_wlast, .m_wvalid, .m_wready, .m_bresp, .m_bvalid, .m_bready);

    // ---- global registers -------------------------------------------------------------------------
    logic [15:0] run_r, sel_r, done_r, idle_r, rsp_r;
    logic        err_r;
    logic [3:0]  rd_lane;
    logic [5:0]  rd_cnt;
    always_ff @(posedge clk) begin
        done_r <= 16'(l_done);
        idle_r <= 16'(l_idle);
        rsp_r <= 16'(l_rsp);
        if (|l_err) err_r <= 1'b1;
        if (rd_cnt != 0) rd_cnt <= rd_cnt - 6'd1;
        if (we0) case (a0)
            A_RUN:   run_r <= d0[15:0];
            A_SEL:   sel_r <= d0[15:0];
            A_ERR:   if (d0[0]) err_r <= 1'b0;
            A_RDSEL: begin rd_lane <= d0[11:8]; rd_cnt <= 6'(RD_WAIT); end
            A_DMA_CTL: begin dma_en <= d0[0]; dma_clr <= d0[1]; end
            A_DMA_BASE: dma_base <= d0;
            A_DMA_LOG2: dma_log2 <= d0[4:0];
            A_DMA_RD: dma_rd <= d0;
            default: ;
        endcase
        if (!(we0 && a0 == A_DMA_CTL)) dma_clr <= 1'b0;
        if (dma_clr) dma_rd <= '0;
        if (rst0) begin
            run_r <= '0; sel_r <= '0; err_r <= 1'b0; rd_lane <= '0; rd_cnt <= '0;
            dma_en <= 1'b0; dma_clr <= 1'b0; dma_rd <= '0; dma_base <= '0; dma_log2 <= 5'd20;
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
            A_GEOM2: g_word <= {VXMASK, 8'(MC), 8'(CB)};
            A_RUN:   g_word <= 32'(run_r);
            A_DONE:  g_word <= 32'(done_r);
            A_IDLE:  g_word <= 32'(idle_r);
            A_SEL:   g_word <= 32'(sel_r);
            A_ERR:   g_word <= 32'(err_r);
            A_RDST:  g_word <= 32'(rd_cnt == 0);
            A_DMA_CTL:  g_word <= 32'(dma_en);
            A_DMA_BASE: g_word <= dma_base;
            A_DMA_LOG2: g_word <= 32'(dma_log2);
            A_DMA_RD:   g_word <= dma_rd;
            A_DMA_WR:   g_word <= dma_wr;
            A_DMA_ST:   g_word <= {dma_nrec[15:0], 15'b0, dma_idle_w && mx_idle};
            A_DMA_NREC: g_word <= dma_nrec;
            A_RSP:   g_word <= 32'(rsp_r);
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
