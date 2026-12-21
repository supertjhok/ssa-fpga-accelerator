// Design B: 64 slots x 512 species x 24 bits, banked by slot mod 4.
// Up to four distinct addresses per candidate. Issue one burst per
// direction per cycle. Each bank serves one read AND one write per cycle.
// The scheduler owns a slot until writeback completes. Read and write
// bursts may overlap on the same bank, but never on the same slot.
`default_nettype none
module lane_b_counts #(parameter bit PIPE_RAM = 0) (
    input wire clk, reset,
    input wire rd_valid,
    output wire rd_ready,
    input wire [5:0] rd_slot,
    input wire [2:0] rd_len,        // 1..4
    input wire [35:0] rd_addr,      // address 0 in low 9 bits
    output logic out_valid,
    output logic [5:0] out_slot,
    output logic [95:0] counts,     // latency 5 or 7. Ignore fields >= rd_len.
    input wire wr_valid,
    output wire wr_ready,
    input wire [5:0] wr_slot,
    input wire [2:0] wr_len,        // 1..4
    input wire [35:0] wr_addr,
    input wire [95:0] wr_data,
    input wire [3:0] wr_mask
);
    localparam int DELAY = PIPE_RAM ? 6 : 4;
    wire [3:0] r_free, w_free;
    wire [95:0] aligned [4];
    assign rd_ready = !reset && r_free[rd_slot[1:0]];
    assign wr_ready = !reset && w_free[wr_slot[1:0]];
    for (genvar b=0; b<4; b++) begin : g_bank
        logic [1:0] rl, wl;
        logic [3:0] rs, ws;
        logic [26:0] ra, wa;
        logic [71:0] wd;
        logic [2:0] wm;
        wire r_start = rd_valid && !reset && r_free[b] && rd_slot[1:0] == b;
        wire w_start = wr_valid && !reset && w_free[b] && wr_slot[1:0] == b;
        assign r_free[b] = rl == 0;
        assign w_free[b] = wl == 0;
        always_ff @(posedge clk) begin
            if (reset) begin
                rl <= 0;
                wl <= 0;
            end else begin
                if (r_start) begin
                    rl <= rd_len[1:0] - 1'b1;
                    rs <= rd_slot[5:2];
                    ra <= rd_addr[35:9];
                end else if (rl != 0) begin
                    rl <= rl-1'b1;
                    ra <= ra >> 9;
                end
                if (w_start) begin
                    wl <= wr_len[1:0] - 1'b1;
                    ws <= wr_slot[5:2];
                    wa <= wr_addr[35:9];
                    wd <= wr_data[95:24];
                    wm <= wr_mask[3:1];
                end else if (wl != 0) begin
                    wl <= wl-1'b1;
                    wa <= wa >> 9;
                    wd <= wd >> 24;
                    wm <= wm >> 1;
                end
            end
        end

        wire [12:0] ri = r_start ? {rd_slot[5:2],rd_addr[8:0]} : {rs,ra[8:0]};
        wire [12:0] wi = w_start ? {wr_slot[5:2],wr_addr[8:0]} : {ws,wa[8:0]};
        wire we = !reset && (w_start ? wr_mask[0] : wl != 0 && wm[0]);
        (* ram_style="block" *) logic [23:0] mem [8192];
        wire [23:0] din = w_start ? wr_data[23:0] : wd[23:0];
        wire re = r_start || rl != 0;
        (* shreg_extract="no" *) logic [23:0] q;
        if (PIPE_RAM) begin : g_pipe
            // Add the same address stage to both ports. Keep the output
            // register distinct from the subsequent burst alignment SRLs.
            logic [12:0] ra_q, wa_q;
            logic [23:0] di_q, dout;
            logic re_q, we_q;
            always_ff @(posedge clk) begin
                ra_q <= ri;
                wa_q <= wi;
                di_q <= din;
                we_q <= we;
                re_q <= re;
                if (we_q) mem[wa_q] <= di_q;
                if (re_q) dout <= mem[ra_q];
                q <= dout;
            end
        end else begin : g_direct
            always_ff @(posedge clk) begin
                if (we) mem[wi] <= din;
                if (re) q <= mem[ri];
            end
        end
        for (genvar j=0; j<4; j++) begin : g_align
            dly #(.W(24), .N(3-j)) align (.clk, .d(q), .q(aligned[b][24*j +: 24]));
        end
    end
    wire [5:0] slot;
    dly #(.W(6), .N(DELAY)) tag (.clk, .d(rd_slot), .q(slot));
    logic [DELAY-1:0] v;
    always_ff @(posedge clk) begin
        v <= reset ? '0 : {v[DELAY-2:0],rd_valid && rd_ready};
        out_valid <= !reset && v[DELAY-1];
        out_slot <= slot;
        counts <= aligned[slot[1:0]];
    end
endmodule
`default_nettype wire
