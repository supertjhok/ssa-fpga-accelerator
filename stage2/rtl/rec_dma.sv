// Record DMA writer: 64-bit beats from ssa_top's record mux into a ring in memory through an AXI4
// write master (on the ZC706: S_AXI_HP0 through an AXI interconnect, which converts to AXI3).
//
// Ring: 2^log2 bytes at base (aligned to its size). Pointers count 8-byte beats and run free:
// wr_ptr = beats whose write response has arrived (in memory); the consumer reports rd_ptr and
// the writer never issues a beat past rd_ptr + ring beats. Bursts are at most 16 beats and never
// cross a 128-byte boundary (so never a 4 KB one): a burst starts when the beats up to the next
// boundary are in the FIFO, or, once the input has been quiet for 16 cycles, with whatever is
// there (the flush at the end of a run). Up to 8 bursts in flight; W follows AW in order.
// Timing: the beats available, the ring room, the beats to the boundary and the next address are
// registered a cycle ahead of the issue decision. That is exact for the decision: an issue sets
// m_awvalid, which blocks the next one for at least a cycle, by when those registers include it;
// otherwise they lag only new input beats and the consumer's progress, which is conservative.
module rec_dma #(
    parameter int FD = 512                       // beat FIFO depth (block RAM)
) (
    input  wire         clk,
    input  wire         rst,
    input  wire         en,
    input  wire         clr,                     // clear pointers (only while idle)
    input  wire  [31:0] base,
    input  wire  [4:0]  log2,
    input  wire  [31:0] rd_ptr,
    output logic [31:0] wr_ptr,
    output logic        idle,                    // FIFO empty and nothing in flight
    output logic [15:0] free,                    // FIFO entries free (registered, conservative)
    input  wire         in_valid,
    input  wire  [63:0] in_data,
    // AXI4 write master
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
    localparam int AW = $clog2(FD);
    assign m_awsize = 3'd3;
    assign m_awburst = 2'b01;
    assign m_awcache = 4'b0011;
    assign m_awprot = 3'b000;
    assign m_wstrb = 8'hFF;
    assign m_bready = 1'b1;

    // ---- beat FIFO: block RAM with a first-word-fall-through output register ----------------------
    (* ram_style = "block" *) logic [63:0] mem [FD];
    logic [AW-1:0] wp, rp;
    logic [AW:0]   nmem;                         // beats in mem (not counting the output register)
    logic          ov;                           // output register valid
    logic [63:0]   od;
    wire pop = m_wvalid && m_wready;
    wire load = nmem != 0 && (!ov || pop);
    always_ff @(posedge clk) begin
        if (in_valid) begin
            mem[wp] <= in_data;
            wp <= wp + 1'b1;
        end
        if (load) begin
            od <= mem[rp];
            rp <= rp + 1'b1;
        end
        nmem <= nmem + (AW+1)'(in_valid) - (AW+1)'(load);
        if (load) ov <= 1'b1;
        else if (pop) ov <= 1'b0;
        if (rst) begin
            wp <= '0; rp <= '0; nmem <= '0; ov <= 1'b0;
        end
    end
    wire [AW+1:0] cnt = (AW+2)'(nmem) + (AW+2)'(ov);      // beats held
    always_ff @(posedge clk) free <= 16'(FD - 2 - 32'(nmem));

    // ---- burst queue ------------------------------------------------------------------------------
    logic [4:0]  lq [8];                         // lengths of the bursts issued on AW
    logic [3:0]  qa, qw, qb;                     // AW (push), W, B pointers (mod 16, depth 8)
    logic [31:0] ip;                             // beats issued on AW
    logic [AW+1:0] pend;                         // beats issued on AW, not yet sent on W
    logic [5:0]  quiet;
    logic [31:0] ring_beats, ring_mask, room, addr;
    logic [4:0]  to_bnd;
    logic [AW+1:0] avail;
    always_ff @(posedge clk) begin
        ring_beats <= 32'd1 << (log2 - 5'd3);
        ring_mask <= ring_beats - 32'd1;
        avail <= cnt - pend;
        room <= rd_ptr + ring_beats - ip;
        to_bnd <= 5'd16 - 5'(ip[3:0]);
        addr <= base + ((ip & ring_mask) << 3);
    end
    wire         flush = quiet[5];
    wire         av_bnd = (AW+2)'(to_bnd) <= avail;
    wire  [4:0]  len = av_bnd ? to_bnd : 5'(avail);
    wire         room_ok = room[31:5] != 0 || room[4:0] >= len;
    wire         can_aw = en && !m_awvalid && (qa - qb) != 4'd8 && avail != 0 &&
                          (av_bnd || flush) && room_ok;
    logic [4:0]  wn;                             // beats sent of the current W burst
    wire         w_act = qw != qa;
    always_ff @(posedge clk) begin
        if (in_valid) quiet <= '0;
        else if (!quiet[5]) quiet <= quiet + 6'd1;
        if (can_aw) begin
            m_awvalid <= 1'b1;
            m_awaddr <= addr;
            m_awlen <= 8'(len - 5'd1);
            lq[qa[2:0]] <= len;
            qa <= qa + 4'd1;
            ip <= ip + 32'(len);
        end else if (m_awready) m_awvalid <= 1'b0;
        pend <= pend + (can_aw ? (AW+2)'(len) : '0) - (AW+2)'(pop);
        if (pop) begin
            if (m_wlast) begin wn <= '0; qw <= qw + 4'd1; end
            else wn <= wn + 5'd1;
        end
        if (m_bvalid) begin
            wr_ptr <= wr_ptr + 32'(lq[qb[2:0]]);
            qb <= qb + 4'd1;
        end
        idle <= cnt == 0 && qb == qa && !m_awvalid;
        if (rst || clr) begin
            m_awvalid <= 1'b0; qa <= '0; qw <= '0; qb <= '0; ip <= '0; pend <= '0; wn <= '0;
            wr_ptr <= '0; quiet <= '0;
        end
    end
    assign m_wvalid = w_act && ov;
    assign m_wdata = od;
    assign m_wlast = wn == lq[qw[2:0]] - 5'd1;
endmodule
