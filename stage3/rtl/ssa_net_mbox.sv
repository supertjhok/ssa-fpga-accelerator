// UDP mailbox: a 256 KiB true dual-port memory shared by the PC (over 10G Ethernet, UDP port
// PORT) and the ARM (32-bit register bus, 200 MHz). The PC writes jobs and reads results; the
// ARM polls the same memory. Nothing in the memory has a fixed meaning to the PL: the layout is
// the ARM program's (stage3/arm/ssajob.c) and the PC's (ssafpga/net.py).
//
// Requests and replies are little-endian 64-bit words:
//   w0 = {seq[31:0], rsv[7:0], op[7:0], MAGIC[15:0]}     (reply: op | 0x80, rsv = status)
//   w1 = {len[31:0], addr[31:0]}                         byte address and length, multiples of 8
//   op 1 WRITE: data words follow; reply = w0, w1
//   op 2 READ:  reply = w0, w1, then len bytes from addr (len <= 8192)
//   op 3 INFO:  reply = w0, w1, {MBOX_BYTES, IMAGE_ID}, {N | M << 16, L}
// status 1: address or length out of range (nothing written, no data returned).
// Every operation is idempotent, so the PC simply repeats a request whose reply was lost.
// Datagrams to other ports, or without MAGIC, are dropped.
module ssa_net_mbox #(
    parameter logic [15:0] PORT     = 16'd1234,
    parameter logic [31:0] IMAGE_ID = 32'h55A00000,
    parameter int          L        = 10,
    parameter int          M        = 16,
    parameter int          N        = 16
) (
    // network side (clk_156)
    input  wire         nclk,
    input  wire         nrst,
    input  wire         rx_hdr_valid,
    output logic        rx_hdr_ready,
    input  wire  [31:0] rx_src_ip,
    input  wire  [15:0] rx_src_port,
    input  wire  [15:0] rx_dst_port,
    input  wire  [63:0] rx_tdata,
    input  wire         rx_tvalid,
    output logic        rx_tready,
    input  wire         rx_tlast,
    output logic        tx_hdr_valid,
    input  wire         tx_hdr_ready,
    output logic [31:0] tx_dst_ip,
    output logic [15:0] tx_src_port,
    output logic [15:0] tx_dst_port,
    output logic [63:0] tx_tdata,
    output logic [7:0]  tx_tkeep,
    output logic        tx_tvalid,
    input  wire         tx_tready,
    output logic        tx_tlast,
    // ARM side (clk, 32-bit words; addr = byte address >> 2)
    input  wire         clk,
    input  wire         mb_we,
    input  wire         mb_re,
    input  wire  [15:0] mb_addr,
    input  wire  [31:0] mb_wdata,
    output logic [31:0] mb_rdata,
    output logic        mb_rvalid,
    // counters (nclk)
    output logic [31:0] n_req
);
    localparam logic [15:0] MAGIC = 16'h55A5;
    localparam int AW = 15;                         // 32 Ki x 64 bit = 256 KiB
    localparam int MBOX_BYTES = 8 << AW;
    localparam int RD_MAX = 8192;

    // ---------------- memory ----------------
    logic          ena, wea;
    logic [AW-1:0] addra;
    logic [63:0]   dina, douta, doutb;
    logic [7:0]    web;

    xpm_memory_tdpram #(
        .ADDR_WIDTH_A(AW), .ADDR_WIDTH_B(AW),
        .BYTE_WRITE_WIDTH_A(8), .BYTE_WRITE_WIDTH_B(8),
        .CLOCKING_MODE("independent_clock"),
        .MEMORY_PRIMITIVE("block"),
        .MEMORY_SIZE(64 << AW),
        .READ_DATA_WIDTH_A(64), .READ_DATA_WIDTH_B(64),
        .WRITE_DATA_WIDTH_A(64), .WRITE_DATA_WIDTH_B(64),
        .READ_LATENCY_A(2), .READ_LATENCY_B(2),
        .WRITE_MODE_A("read_first"), .WRITE_MODE_B("read_first"),
        .USE_MEM_INIT(0)
    ) u_mem (
        .clka(nclk), .rsta(1'b0), .ena(ena), .regcea(1'b1), .wea({8{wea}}), .addra(addra), .dina(dina),
        .douta(douta),
        .clkb(clk), .rstb(1'b0), .enb(mb_we | mb_re), .regceb(1'b1), .web(web), .addrb(mb_addr[AW:1]),
        .dinb({mb_wdata, mb_wdata}), .doutb(doutb),
        .sleep(1'b0), .injectsbiterra(1'b0), .injectdbiterra(1'b0), .injectsbiterrb(1'b0),
        .injectdbiterrb(1'b0), .sbiterra(), .dbiterra(), .sbiterrb(), .dbiterrb()
    );

    // ARM port: 32-bit halves of the 64-bit words
    assign web = !mb_we ? 8'h00 : (mb_addr[0] ? 8'hF0 : 8'h0F);
    logic [1:0] rv, hi;
    always_ff @(posedge clk) begin
        rv <= {rv[0], mb_re};
        hi <= {hi[0], mb_addr[0]};
        mb_rvalid <= rv[1];
        mb_rdata  <= hi[1] ? doutb[63:32] : doutb[31:0];
    end

    // ---------------- network FSM ----------------
    typedef enum logic [3:0] {IDLE, DROP, H0, H1, WDATA, DRAIN, THDR, TW0, TW1, RISSUE, RWAIT, RSEND} st_t;
    st_t st;
    logic [31:0] seq, addr, len;
    logic [7:0]  op, status;
    logic [31:0] src_ip;
    logic [15:0] src_port;
    logic [AW-1:0] wp;                              // word pointer
    logic [12:0] left;                              // reply data words left (<= 1024)
    logic [1:0]  wcnt;
    logic        info;
    logic [63:0] word;

    wire [63:0] w0r = {seq, status, op | 8'h80, MAGIC};
    wire [63:0] w1r = {len, addr};
    wire [63:0] info0 = {32'(MBOX_BYTES), IMAGE_ID};
    wire [63:0] info1 = {32'(N) | (32'(M) << 16), 32'(L)};

    // request checks, from w1
    wire [31:0] a1 = rx_tdata[31:0], n1 = rx_tdata[63:32];
    wire        rng_ok = a1[2:0] == 3'd0 && n1[2:0] == 3'd0 && {1'b0, a1} + {1'b0, n1} <= 33'(MBOX_BYTES)
                         && (op != 8'd2 || n1 <= RD_MAX);

    assign rx_hdr_ready = st == IDLE;
    assign rx_tready    = st == DROP || st == H0 || st == H1 || st == WDATA || st == DRAIN;
    assign tx_hdr_valid = st == THDR;
    assign tx_dst_ip    = src_ip;
    assign tx_dst_port  = src_port;
    assign tx_src_port  = PORT;
    assign tx_tkeep     = 8'hFF;
    assign tx_tvalid    = st == TW0 || st == TW1 || st == RSEND;
    assign tx_tdata     = st == TW0 ? w0r : st == TW1 ? w1r : word;
    assign tx_tlast     = (st == TW1 && left == 0) || (st == RSEND && left == 1);

    assign ena   = wea || st == RISSUE;
    assign addra = wp;
    assign dina  = rx_tdata;
    assign wea   = st == WDATA && rx_tvalid && left != 0;

    always_ff @(posedge nclk) begin
        case (st)
            IDLE: if (rx_hdr_valid) begin
                src_ip <= rx_src_ip; src_port <= rx_src_port;
                st <= rx_dst_port == PORT ? H0 : DROP;
            end
            DROP: if (rx_tvalid && rx_tlast) st <= IDLE;
            H0: if (rx_tvalid) begin
                op <= rx_tdata[23:16]; seq <= rx_tdata[63:32];
                if (rx_tlast) st <= IDLE;
                else st <= rx_tdata[15:0] == MAGIC ? H1 : DROP;
            end
            H1: if (rx_tvalid) begin
`ifdef MBOX_DEBUG
                $display("H1 op=%h a=%h n=%h ok=%b", op, a1, n1, rng_ok);
`endif
                addr <= a1; len <= n1;
                wp <= a1[AW+2:3];
                info <= op == 8'd3;
                n_req <= n_req + 1;
                if (op == 8'd1 || op == 8'd2) begin
                    status <= rng_ok ? 8'd0 : 8'd1;
                    left <= !rng_ok ? 13'd0 : op == 8'd1 ? 13'(n1[31:3] > 1024 ? 1024 : n1[31:3]) : 13'(n1[31:3]);
                end else begin
                    status <= 8'd0;
                    left <= op == 8'd3 ? 13'd2 : 13'd0;
                end
                st <= rx_tlast ? THDR : (op == 8'd1 && rng_ok) ? WDATA : DRAIN;
            end
            WDATA: if (rx_tvalid) begin
                if (left != 0) begin wp <= wp + 1'b1; left <= left - 1'b1; end
                if (rx_tlast) st <= THDR;
            end
            DRAIN: if (rx_tvalid && rx_tlast) st <= THDR;
            THDR: if (tx_hdr_ready) begin
                st <= TW0;
                if (op == 8'd1) left <= 13'd0;        // a write's reply carries no data
                wp <= addr[AW+2:3];
            end
            TW0: if (tx_tready) st <= TW1;
            TW1: if (tx_tready) begin
                st <= left == 0 ? IDLE : info ? RSEND : RISSUE;
                if (info) word <= info0;
            end
            RISSUE: begin wcnt <= 2'd2; st <= RWAIT; end
            RWAIT: if (wcnt == 0) begin word <= douta; st <= RSEND; end else wcnt <= wcnt - 1'b1;
            RSEND: if (tx_tready) begin
                left <= left - 1'b1;
                wp <= wp + 1'b1;
                st <= left == 1 ? IDLE : info ? RSEND : RISSUE;
                if (info) word <= info1;
            end
            default: st <= IDLE;
        endcase
        if (nrst) begin st <= IDLE; n_req <= 0; end
    end
endmodule
