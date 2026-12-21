// Design B mass action, up to four molecules. The host folds symmetry
// factors into C. Repeated species carry offsets 0,1,... and unused
// factors are supplied as count=1, offset=0. One result per cycle.
`default_nettype none
module lane_b_rate (
    input  wire clk,
    input  wire reset,
    input  wire valid,
    input  wire [95:0] counts,
    input  wire [7:0] offsets,
    input  wire [23:0] mantissa,
    input  wire signed [7:0] rate_shift, // -120..63, includes the tree's fraction bits
    output wire out_valid,
    output logic [63:0] rate,
    output logic range_error
);
    localparam int PAIR = 4, SCALE = 6, FINAL = 10;
    localparam int MUL = 1 + PAIR + SCALE + FINAL;
    localparam int LATENCY = MUL + 4;
    logic [LATENCY-1:0] pipe;
    always_ff @(posedge clk)
        if (reset) pipe <= '0;
        else pipe <= {pipe[LATENCY-2:0], valid};
    assign out_valid = pipe[LATENCY-1];

    logic [23:0] f [4];
    for (genvar i=0; i<4; i++) begin : g_factor
        wire [23:0] x = counts[24*i +: 24];
        wire [23:0] d = {22'b0, offsets[2*i +: 2]};
        always_ff @(posedge clk) f[i] <= x > d ? x-d : 24'd0;
    end
    wire signed [49:0] pair_p [2];
    for (genvar i=0; i<2; i++) begin : g_pair
        mulp #(.A(25), .B(25), .STAGES(PAIR)) pair_mul (
            .clk, .a({1'b0,f[2*i]}), .b({1'b0,f[2*i+1]}), .p(pair_p[i]));
    end
    wire [23:0] c;
    wire [47:0] other;
    wire signed [73:0] scaled;
    wire signed [121:0] p;
    dly #(.W(24), .N(1+PAIR)) dc (.clk, .d(mantissa), .q(c));
    dly #(.W(48), .N(SCALE)) db (.clk, .d(pair_p[1][47:0]), .q(other));
    mulp #(.A(49), .B(25), .STAGES(SCALE)) scale_mul (
        .clk, .a({1'b0,pair_p[0][47:0]}), .b({1'b0,c}), .p(scaled));
    mulp #(.A(73), .B(49), .STAGES(FINAL)) final_mul (
        .clk, .a({1'b0,scaled[71:0]}), .b({1'b0,other}), .p(p));

    // The low bit after alignment is the round bit. Retain all high
    // bits for the overflow check, including carry from rounding.
    wire [7:0] shift;
    dly #(.W(8), .N(MUL)) ds (.clk, .d(8'd63 - rate_shift), .q(shift));
    logic [183:0] coarse, aligned;
    logic [3:0] fine;
    logic nonzero1, nonzero2, nonzero3, wide;
    logic [64:0] rounded;
    always_ff @(posedge clk) begin
        coarse <= {p[119:0],64'b0} >> {shift[7:4],4'b0};
        nonzero1 <= |p;
        fine <= shift[3:0];
        aligned <= coarse >> fine;
        nonzero2 <= nonzero1;
        rounded <= {1'b0,aligned[64:1]} + 65'(aligned[0]);
        wide <= |aligned[183:65];
        nonzero3 <= nonzero2;
        rate <= rounded[63:0];
        range_error <= wide || rounded[64] || (nonzero3 && !(|rounded));
    end
endmodule
`default_nettype wire
