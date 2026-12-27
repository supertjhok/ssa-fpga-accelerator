// Common blocks of the Design A lane. Every arithmetic step mirrors stage1/ssa_model (the
// specification) bit for bit; comments name the Python function each block reproduces.
`default_nettype none

// N-cycle delay line, no reset (maps to SRLs). N = 0 is a wire.
module dly #(parameter int W = 1, parameter int N = 1) (
    input  wire          clk,
    input  wire [W-1:0]  d,
    output wire [W-1:0]  q
);
    if (N == 0) begin : g_wire
        assign q = d;
    end else begin : g_sr
        logic [W-1:0] sr [N];
        always_ff @(posedge clk) begin
            sr[0] <= d;
            for (int i = 1; i < N; i++) sr[i] <= sr[i-1];
        end
        assign q = sr[N-1];
    end
endmodule

// Signed multiplier, STAGES cycles from a/b to p (input registers + product pipeline), so the
// tools can use the DSP48 A/B, M and P registers and, for wide products, cascade stages.
// keep_hierarchy: Vivado 2026.1 otherwise pulls registers from outside into a wide product's cascade
// unevenly (diffuse_unit: the operand register vf3 became an extra B stage of the high DSP only, so the
// partial products of n * v_fix met a cycle apart: wrong normal-path draws on the board, reproduced at
// gate level by stage2/sim_diffuse.py --netlist). Inside the boundary its own registers fill the DSPs.
(* keep_hierarchy = "yes" *)
module mulp #(parameter int A = 25, parameter int B = 18, parameter int STAGES = 3) (
    input  wire                   clk,
    input  wire signed [A-1:0]    a,
    input  wire signed [B-1:0]    b,
    output wire signed [A+B-1:0]  p
);
    logic signed [A-1:0]   ar;
    logic signed [B-1:0]   br;
    logic signed [A+B-1:0] pr [STAGES-1];
    always_ff @(posedge clk) begin
        ar <= a;
        br <= b;
        pr[0] <= ar * br;
        for (int i = 1; i < STAGES - 1; i++) pr[i] <= pr[i-1];
    end
    assign p = pr[STAGES-2];
endmodule

package ssa_fn;
    // Python int.bit_length() of an unsigned value
    function automatic int bitlen64(input logic [63:0] v);
        bitlen64 = 0;
        for (int i = 0; i < 64; i++) if (v[i]) bitlen64 = i + 1;
    endfunction
endpackage

// round_sig(v, 24) of stage1 lane_a: v rounded half up to 24 significant bits, returned as a
// 24-bit mantissa m and shift s with value m << s. A carry to 2^24 is renormalised to
// (2^23, s + 1): same value, and m always fits 24 bits. Latency 3, one short step per stage:
//   1. s = max(0, bitlen(v) - 24)
//   2. q = v >> (s - 1): the 25 bits down to the rounding bit (bitlen(q) = 25 when s > 0)
//   3. m = (q + 1) >> 1, or 2^23 with s + 1 when q is all ones (the carry case)
module round_sig24 #(parameter int IW = 48) (
    input  wire              clk,
    input  wire  [IW-1:0]    v,
    output logic [23:0]      m,
    output logic [6:0]       s
);
    import ssa_fn::*;
    logic [IW-1:0] v1;
    logic [6:0]    s1, s2;
    logic [24:0]   q2;
    wire  [6:0]    bl = 7'(bitlen64(64'(v)));
    always_ff @(posedge clk) begin
        v1 <= v;
        s1 <= (bl > 7'd24) ? bl - 7'd24 : 7'd0;
    end
    always_ff @(posedge clk) begin
        q2 <= (s1 == 0) ? {1'b0, v1[23:0]} : 25'(v1 >> (s1 - 7'd1));
        s2 <= s1;
    end
    always_ff @(posedge clk) begin
        if (s2 == 0) begin
            m <= q2[23:0];
            s <= 7'd0;
        end else if (&q2) begin
            m <= 24'h800000;
            s <= s2 + 7'd1;
        end else begin
            m <= 24'((q2 + 25'd1) >> 1);
            s <= s2;
        end
    end
endmodule

// round_sig24 with the number of kept bits chosen by a static input: 17 (r17) or 24
module round_sig_sel #(parameter int IW = 34) (
    input  wire              clk,
    input  wire              r17,
    input  wire  [IW-1:0]    v,
    output logic [23:0]      m,
    output logic [6:0]       s
);
    import ssa_fn::*;
    logic [IW-1:0] v1;
    logic [6:0]    s1, s2;
    logic [24:0]   q2;
    wire  [6:0]    bl = 7'(bitlen64(64'(v)));
    wire  [6:0]    keep = r17 ? 7'd17 : 7'd24;
    wire  [24:0]   up = (q2 + 25'd1) >> 1;         // q2 < 2^25, or < 2^18 with r17
    wire           carry = r17 ? &q2[17:0] : &q2;
    always_ff @(posedge clk) begin
        v1 <= v;
        s1 <= (bl > keep) ? bl - keep : 7'd0;
        q2 <= (s1 == 0) ? {1'b0, v1[23:0]} : 25'(v1 >> (s1 - 7'd1));
        s2 <= s1;
        if (s2 == 0) begin
            m <= q2[23:0];
            s <= 7'd0;
        end else if (carry) begin
            m <= r17 ? 24'h010000 : 24'h800000;
            s <= s2 + 7'd1;
        end else begin
            m <= up[23:0];
            s <= s2;
        end
    end
endmodule

// SegPoly of stage1 funcunit (k = 8 segments bits, degree 2, D = 24, G = 4), coefficient ROM from
// lane_model_pkg: SEL 0 = -ln(1+x) table (NL_*), SEL 1 = 1/(1+x) table (RC_*).
//   s = X >> (XIN-8); t = (X >> (XIN-32)) & (2^24-1)
//   acc = c2; acc = c1 + round(acc*t >> 24); acc = c0 + round(acc*t >> 24); out = round(acc >> 4)
// Latency LAT = 10 from X to y.
module segpoly #(parameter int SEL = 0, parameter int OW = 48) (
    input  wire              clk,
    input  wire  [63:0]      X,      // XIN-bit input, zero-extended
    output logic [OW-1:0]    y
);
    import lane_model_pkg::*;
    localparam int XIN = SEL ? RC_XIN : NL_XIN;
    localparam int CW0 = SEL ? RC_CW0 : NL_CW0;
    localparam int CW1 = SEL ? RC_CW1 : NL_CW1;
    localparam int CW2 = SEL ? RC_CW2 : NL_CW2;
    localparam int A1W = (CW1 > CW2 + 2 ? CW1 : CW2 + 2) + 1;   // acc after step 1
    localparam int A0W = (CW0 > A1W + 2 ? CW0 : A1W + 2) + 1;   // acc after step 2

    // stage 1: ROM read (registered) and offset
    logic [7:0]             seg;
    logic [23:0]            t0;
    logic signed [CW0-1:0]  c0_r;
    logic signed [CW1-1:0]  c1_r;
    logic signed [CW2-1:0]  c2_r;
    assign seg = X[XIN-1 -: 8];
    always_ff @(posedge clk) begin
        t0 <= X[XIN-9 -: 24];
        if (SEL) begin
            c0_r <= CW0'(RC_C0[seg]); c1_r <= CW1'(RC_C1[seg]); c2_r <= CW2'(RC_C2[seg]);
        end else begin
            c0_r <= CW0'(NL_C0[seg]); c1_r <= CW1'(NL_C1[seg]); c2_r <= CW2'(NL_C2[seg]);
        end
    end
    // stage 2-4: m1 = c2 * t
    logic signed [CW2+25-1:0] m1;
    mulp #(.A(CW2), .B(25), .STAGES(3)) u_m1 (.clk(clk), .a(c2_r), .b($signed({1'b0, t0})), .p(m1));
    logic signed [CW1-1:0] c1_d; logic signed [CW0-1:0] c0_d; logic [23:0] t_d;
    dly #(.W(CW1), .N(3)) d_c1 (.clk(clk), .d(c1_r), .q(c1_d));
    dly #(.W(CW0), .N(4)) d_c0 (.clk(clk), .d(c0_r), .q(c0_d));     // to stage 5
    dly #(.W(24),  .N(4)) d_t  (.clk(clk), .d(t0),   .q(t_d));
    // stage 5: acc1
    logic signed [A1W-1:0] acc1;
    always_ff @(posedge clk) acc1 <= A1W'(c1_d) + A1W'((m1 + (1 <<< 23)) >>> 24);
    // stage 6-8: m0 = acc1 * t
    logic signed [A1W+25-1:0] m0;
    mulp #(.A(A1W), .B(25), .STAGES(3)) u_m0 (.clk(clk), .a(acc1), .b($signed({1'b0, t_d})), .p(m0));
    logic signed [CW0-1:0] c0_d2;
    dly #(.W(CW0), .N(3)) d_c0b (.clk(clk), .d(c0_d), .q(c0_d2));      // to stage 8
    // stage 9: acc0; stage 10: final rounding
    logic signed [A0W-1:0] acc0;
    always_ff @(posedge clk) acc0 <= A0W'(c0_d2) + A0W'((m0 + (1 <<< 23)) >>> 24);
    always_ff @(posedge clk) y <= OW'((acc0 + 8) >>> 4);
endmodule

// One xoroshiro128** step (stage1 xoroshiro.step) -- state update only.
function automatic logic [127:0] xoro_next_state(input logic [127:0] s);
    logic [63:0] s0, s1;
    s0 = s[63:0];
    s1 = s[127:64] ^ s0;
    xoro_next_state = {{s1[26:0], s1[63:27]},                       // rotl(s1, 37)
                       {s0[39:0], s0[63:40]} ^ s1 ^ (s1 << 16)};      // rotl(s0, 24) ^ s1 ^ s1 << 16
endfunction

`default_nettype wire
