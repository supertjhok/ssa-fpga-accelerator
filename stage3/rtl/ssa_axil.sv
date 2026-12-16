// AXI4-Lite slave -> ssa_top register bus. One transaction at a time: a write waits for both its
// address and data, issues one bus write and answers OKAY; a read issues one bus read and returns
// bus_rdata when bus_rvalid arrives. Byte address bits [AW+1:2] are the bus's word address
// (AW = 12: 16 KiB, the register map; the 10G images use AW = 17 to reach the mailbox too).
module ssa_axil #(
    parameter int AW = 12
) (
    input  wire         clk,
    input  wire         rst,
    // AXI4-Lite
    input  wire  [31:0] s_awaddr,
    input  wire         s_awvalid,
    output logic        s_awready,
    input  wire  [31:0] s_wdata,
    input  wire  [3:0]  s_wstrb,
    input  wire         s_wvalid,
    output logic        s_wready,
    output logic [1:0]  s_bresp,
    output logic        s_bvalid,
    input  wire         s_bready,
    input  wire  [31:0] s_araddr,
    input  wire         s_arvalid,
    output logic        s_arready,
    output logic [31:0] s_rdata,
    output logic [1:0]  s_rresp,
    output logic        s_rvalid,
    input  wire         s_rready,
    // ssa_top bus
    output logic        bus_we,
    output logic        bus_re,
    output logic [AW-1:0] bus_addr,
    output logic [31:0] bus_wdata,
    input  wire  [31:0] bus_rdata,
    input  wire         bus_rvalid
);
    typedef enum logic [2:0] {IDLE, WRESP, RWAIT, RRESP} st_t;
    st_t st;
    logic aw_ok, w_ok;
    logic [AW-1:0] awa;
    logic [31:0] wd;

    assign s_bresp = 2'b00;
    assign s_rresp = 2'b00;

    always_ff @(posedge clk) begin
        bus_we <= 1'b0;
        bus_re <= 1'b0;
        s_awready <= 1'b0;
        s_wready <= 1'b0;
        s_arready <= 1'b0;
        case (st)
            IDLE: begin
                // collect a write's address and data (either may come first)
                if (s_awvalid && !aw_ok && !s_awready) begin s_awready <= 1'b1; awa <= s_awaddr[AW+1:2]; aw_ok <= 1'b1; end
                if (s_wvalid && !w_ok && !s_wready) begin s_wready <= 1'b1; wd <= s_wdata; w_ok <= 1'b1; end
                if (aw_ok && w_ok) begin
                    bus_we <= 1'b1; bus_addr <= awa; bus_wdata <= wd;
                    aw_ok <= 1'b0; w_ok <= 1'b0;
                    s_bvalid <= 1'b1;
                    st <= WRESP;
                end else if (s_arvalid && !aw_ok && !w_ok && !s_arready) begin
                    s_arready <= 1'b1;
                    bus_re <= 1'b1; bus_addr <= s_araddr[AW+1:2];
                    st <= RWAIT;
                end
            end
            WRESP: if (s_bready) begin s_bvalid <= 1'b0; st <= IDLE; end
            RWAIT: if (bus_rvalid) begin s_rdata <= bus_rdata; s_rvalid <= 1'b1; st <= RRESP; end
            RRESP: if (s_rready) begin s_rvalid <= 1'b0; st <= IDLE; end
            default: st <= IDLE;
        endcase
        if (rst) begin
            st <= IDLE; aw_ok <= 1'b0; w_ok <= 1'b0; s_bvalid <= 1'b0; s_rvalid <= 1'b0;
        end
    end
endmodule
