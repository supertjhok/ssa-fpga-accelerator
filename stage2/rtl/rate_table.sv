// Tabulated propensity f(x) of one species count (docs/rational_lane.md): bit-exact with
// stage1/ssa_model/rate_table.py, which defines the address, the entry and the arithmetic. The contents
// are loaded per reaction, so the unit serves any nonnegative law of one count (Hill, Michaelis-Menten, ...).
//
// 64 segments per octave, every count up to 127 with its own entry; entry {s 7, c2 17s, c1 23s, c0 25}:
//   acc = c1 + (c2 t >>> 9),  m = ({c0, 10'b0} + acc t) >> 11,  f = m 2^(s - bias)
// Latency 11 from x to m and s; one result per clock. 2 RAMB36 and 2 DSP.
`default_nettype none
module rate_table (
    input  wire          clk,
    input  wire  [16:0]  x,
    input  wire          we,                    // load an entry (only while the lane is idle)
    input  wire  [9:0]   wa,
    input  wire  [71:0]  wd,
    output logic [23:0]  m,
    output logic [6:0]   s
);
    // 1: entry address and offset. x >= 64: shift the leading one to bit 16; the six bits below it are
    // the segment, the next ten the offset
    logic [9:0] a1, t1;
    always_ff @(posedge clk) begin
        automatic logic [4:0] u1 = 0;           // u + 1 = bitlen(x) - 6, 0 below 64
        automatic logic [16:0] n;
        for (int i = 6; i < 17; i++) if (x[i]) u1 = 5'(i - 5);
        n = x << (5'd11 - u1);
        a1 <= (u1 == 0) ? {4'b0, x[5:0]} : {u1[3:0], n[15:10]};
        t1 <= (u1 == 0) ? 10'd0 : n[9:0];
    end
    // 2, 3: the table and its output register
    (* ram_style = "block" *) logic [71:0] mem [1024];
    logic [71:0] q0, q1;
    wire [9:0] a = we ? wa : a1;
    always_ff @(posedge clk) begin
        if (we) mem[a] <= wd;
        q0 <= mem[a];
        q1 <= q0;
    end
    logic [9:0] t3;
    dly #(.W(10), .N(2)) d_t3 (.clk(clk), .d(t1), .q(t3));
    // 4-6: c2 t
    logic signed [27:0] p2;
    mulp #(.A(17), .B(11), .STAGES(3)) u_p2 (.clk(clk), .a($signed(q1[64:48])), .b($signed({1'b0, t3})), .p(p2));
    logic [22:0] c1_6; logic [9:0] t7;
    dly #(.W(23), .N(3)) d_c1 (.clk(clk), .d(q1[47:25]), .q(c1_6));
    dly #(.W(10), .N(4)) d_t7 (.clk(clk), .d(t3), .q(t7));
    // 7: acc
    logic signed [23:0] acc;
    always_ff @(posedge clk) acc <= 24'($signed(c1_6)) + 24'(p2 >>> 9);
    // 8-10: acc t
    logic signed [34:0] p1;
    mulp #(.A(24), .B(11), .STAGES(3)) u_p1 (.clk(clk), .a(acc), .b($signed({1'b0, t7})), .p(p1));
    logic [24:0] c0_10; logic [6:0] s_10;
    dly #(.W(25), .N(7)) d_c0 (.clk(clk), .d(q1[24:0]), .q(c0_10));
    dly #(.W(7),  .N(7)) d_s  (.clk(clk), .d(q1[71:65]), .q(s_10));
    // 11: m
    always_ff @(posedge clk) begin
        m <= 24'(($signed({2'b00, c0_10, 10'b0}) + 37'(p1)) >>> 11);
        s <= s_10;
    end
endmodule
`default_nettype wire
