// Time-dependent thinning at the candidate timestamp. Class zero is unity.
// A class holds 256 affine segments of envelope/instantaneous rate in Q5.27.
// Register 32 loads the time shift. Register 33 commits {slope,intercept}.
`default_nettype none
module lane_b_thinning (
    input wire clk,load,retire,
    input wire [11:0] addr,
    input wire [31:0] value,
    input wire [63:0] data,arrival,
    input wire [3:0] retiring,slot,
    input wire [1:0] group_id,
    input wire [79:0] threshold10,
    output wire [63:0] test33
);
    // Retire is architectural, including when a descriptor misses. Its slot
    // cannot issue again until replay has consumed the saved timestamp.
    logic [5:0] shift;
    logic [63:0] t0,t1,t2;
    logic [27:0] t3;
    always_ff @(posedge clk) begin
        if (load && addr==32) shift <= value[5:0];
        t0 <= arrival;
        t1 <= t0 >> {shift[5:4],4'b0};
        t2 <= t1 >> {shift[3:2],2'b0};
        t3 <= 28'(t2 >> shift[1:0]);
    end
    wire publish;
    wire [3:0] dest;
    dly #(.W(5),.N(4)) tag (.clk,.d({retire,retiring}),.q({publish,dest}));
    (* ram_style="distributed" *) logic [27:0] stamp [16];
    always_ff @(posedge clk) if (publish) stamp[dest] <= t3;

    (* ram_style="distributed" *) logic [63:0] knots [1024];
    logic [27:0] pos1;
    logic [1:0] class1;
    logic [63:0] pair2;
    logic [19:0] frac2;
    always_ff @(posedge clk) begin
        if (load && addr==33) knots[value[9:0]] <= data;
        pos1 <= stamp[slot];
        class1 <= group_id;
        pair2 <= knots[{class1,pos1[27:20]}];
        frac2 <= pos1[19:0];
    end
    wire signed [52:0] product7;
    wire [31:0] base7;
    mulp #(.A(32),.B(21),.STAGES(5)) interp (.clk,.a(pair2[63:32]),
        .b({1'b0,frac2}),.p(product7));
    dly #(.W(32),.N(5)) offset (.clk,.d(pair2[31:0]),.q(base7));
    logic [31:0] inverse8;
    wire [31:0] inverse10;
    wire dynamic7;
    dly #(.W(1),.N(7)) active (.clk,.d(|group_id),.q(dynamic7));
    always_ff @(posedge clk)
        inverse8 <= dynamic7 ? base7+product7[51:20] : 32'h08000000;
    dly #(.W(32),.N(2)) align_inv (.clk,.d(inverse8),.q(inverse10));

    // Retain 16 guard bits from U*mass. Overflow must reject, never wrap.
    wire signed [113:0] adjusted22;
    mulp #(.A(81),.B(33),.STAGES(12)) adjust (.clk,.a({1'b0,threshold10}),
        .b({1'b0,inverse10}),.p(adjusted22));
    logic [63:0] test23;
    always_ff @(posedge clk)
        test23 <= |adjusted22[113:107] ? '1 : adjusted22[106:43];
    dly #(.W(64),.N(10)) finish (.clk,.d(test23),.q(test33));
endmodule
`default_nettype wire
