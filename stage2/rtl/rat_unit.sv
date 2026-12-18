// One rational propensity unit, for the R3 cost study (docs/board_tier1.md §6): an out-of-context
// build measures its LUT/DSP/BRAM cost against the lane's per-reaction cost. Not yet a specified
// datapath (no stage-1 model, no bit-exact copy): the formats are the lane's (24-bit significand +
// exponent, the segmented-polynomial reciprocal), the structure is what a lane slot would need.
//
//   a = c * x^n / (Kn + x^n),  n = 1..4   (Hill; n = 1: Michaelis-Menten)
//
// x: a count (CB bits); Kn = K^n and c (the rate constant times its volume factor) as {24-bit
// significand with its top bit set, signed exponent}, per reaction from configuration. One result
// per clock, fully pipelined. Output: {significand, exponent} of a, zero flag for x = 0.
module rat_unit #(parameter int CB = 17) (
    input  wire                clk,
    input  wire  [CB-1:0]      x,
    input  wire  [1:0]         nm1,          // n - 1
    input  wire  [23:0]        kn_m,
    input  wire  signed [11:0] kn_e,
    input  wire  [23:0]        c_m,
    input  wire  signed [11:0] c_e,
    output logic [23:0]        a_m,
    output logic signed [11:0] a_e,
    output logic               a_zero
);
    // ---- 1: x as a float: m in [2^23, 2^24), x = m * 2^e ---------------------------------------
    logic [23:0] xm; logic signed [11:0] xe; logic xz;
    always_ff @(posedge clk) begin
        automatic int nb = 0;
        for (int i = 0; i < CB; i++) if (x[i]) nb = i + 1;
        xm <= 24'(64'(x) << (24 - nb));
        xe <= 12'(nb - 24);
        xz <= x == 0;
    end
    // ---- 2: x^2 (3-stage multiply, round) --------------------------------------------------------
    localparam int ML = 3;
    logic signed [49:0] p2;
    mulp #(.A(25), .B(25), .STAGES(ML)) u_x2 (.clk(clk), .a($signed({1'b0, xm})), .b($signed({1'b0, xm})), .p(p2));
    logic [23:0] xm_d; logic signed [11:0] xe_d;
    dly #(.W(24), .N(ML)) d_xm (.clk(clk), .d(xm), .q(xm_d));
    dly #(.W(12), .N(ML)) d_xe (.clk(clk), .d(xe), .q(xe_d));
    logic [23:0] x2m; logic signed [11:0] x2e; logic [23:0] x1m; logic signed [11:0] x1e;
    always_ff @(posedge clk) begin
        if (p2[47]) begin x2m <= p2[47:24]; x2e <= 2 * xe_d + 24; end
        else        begin x2m <= p2[46:23]; x2e <= 2 * xe_d + 23; end
        x1m <= xm_d; x1e <= xe_d;
    end
    // ---- 3: x^3 = x^2 x, x^4 = x^2 x^2 (in parallel), select x^n ---------------------------------
    logic signed [49:0] p3, p4;
    mulp #(.A(25), .B(25), .STAGES(ML)) u_x3 (.clk(clk), .a($signed({1'b0, x2m})), .b($signed({1'b0, x1m})), .p(p3));
    mulp #(.A(25), .B(25), .STAGES(ML)) u_x4 (.clk(clk), .a($signed({1'b0, x2m})), .b($signed({1'b0, x2m})), .p(p4));
    logic [23:0] x2m_d, x1m_d; logic signed [11:0] x2e_d, x1e_d;
    dly #(.W(24), .N(ML)) d_a (.clk(clk), .d(x2m), .q(x2m_d));
    dly #(.W(24), .N(ML)) d_b (.clk(clk), .d(x1m), .q(x1m_d));
    dly #(.W(12), .N(ML)) d_c (.clk(clk), .d(x2e), .q(x2e_d));
    dly #(.W(12), .N(ML)) d_e (.clk(clk), .d(x1e), .q(x1e_d));
    localparam int T_N = 1 + ML + 1 + ML;        // nm1 and the zero flag to the select stage
    logic [1:0] nm1_d; logic xz_d;
    dly #(.W(2), .N(T_N)) d_n (.clk(clk), .d(nm1), .q(nm1_d));
    dly #(.W(1), .N(T_N - 1)) d_z (.clk(clk), .d(xz), .q(xz_d));
    logic [23:0] hm; logic signed [11:0] he; logic hz;
    always_ff @(posedge clk) begin
        hz <= xz_d;
        case (nm1_d)
            2'd0: begin hm <= x1m_d; he <= x1e_d; end
            2'd1: begin hm <= x2m_d; he <= x2e_d; end
            2'd2: if (p3[47]) begin hm <= p3[47:24]; he <= x2e_d + x1e_d + 24; end
                  else        begin hm <= p3[46:23]; he <= x2e_d + x1e_d + 23; end
            default: if (p4[47]) begin hm <= p4[47:24]; he <= 2 * x2e_d + 24; end
                     else        begin hm <= p4[46:23]; he <= 2 * x2e_d + 23; end
        endcase
    end
    localparam int T_H = T_N + 1;                // x^n valid
    // ---- 4: D = Kn + x^n (align, add, normalise) ---------------------------------------------------
    logic [23:0] kn_md, c_md; logic signed [11:0] kn_ed, c_ed;
    dly #(.W(24), .N(T_H)) d_km (.clk(clk), .d(kn_m), .q(kn_md));
    dly #(.W(12), .N(T_H)) d_ke (.clk(clk), .d(kn_e), .q(kn_ed));
    logic [48:0] sa, sb; logic signed [11:0] de; logic [23:0] hm_a; logic signed [11:0] he_a; logic hz_a;
    always_ff @(posedge clk) begin               // stage a: order and shift
        automatic logic signed [12:0] diff = 13'(he) - 13'(kn_ed);
        automatic logic [5:0] sh;
        if (diff >= 0) begin
            sh = diff > 48 ? 6'd48 : 6'(diff);
            sa <= {1'b0, hm, 24'b0};  sb <= {1'b0, kn_md, 24'b0} >> sh;  de <= he;
        end else begin
            sh = -diff > 48 ? 6'd48 : 6'(-diff);
            sa <= {1'b0, kn_md, 24'b0}; sb <= {1'b0, hm, 24'b0} >> sh;   de <= kn_ed;
        end
        hm_a <= hm; he_a <= he; hz_a <= hz;
    end
    logic [48:0] sum; logic signed [11:0] de_b; logic [23:0] hm_b; logic signed [11:0] he_b; logic hz_b;
    always_ff @(posedge clk) begin               // stage b: add
        sum <= sa + sb; de_b <= de; hm_b <= hm_a; he_b <= he_a; hz_b <= hz_a;
    end
    logic [62:0] Xr; logic signed [11:0] De; logic [23:0] hm_c; logic signed [11:0] he_c; logic hz_c;
    always_ff @(posedge clk) begin               // stage c: normalise to the reciprocal's input
        automatic logic [63:0] xn = 64'(sum) << 15;   // sum < 2^49: the top bit lands at 63 or 62
        if (sum[48]) begin Xr <= xn[62:0]; De <= de_b + 1; end
        else         begin Xr <= {xn[61:0], 1'b0}; De <= de_b; end
        hm_c <= hm_b; he_c <= he_b; hz_c <= hz_b;
    end
    localparam int T_X = T_H + 3;
    // ---- 5: R = 1 / D (the lane's segmented polynomial), round to 24 bits --------------------------
    logic [34:0] Rraw;
    segpoly #(.SEL(1), .OW(35)) u_recip (.clk(clk), .X(64'(Xr)), .y(Rraw));
    logic [23:0] Rm; logic [6:0] sR;
    round_sig24 #(.IW(35)) u_rr (.clk(clk), .v(Rraw), .m(Rm), .s(sR));
    localparam int T_R = T_X + 10 + 3;           // segpoly 10, round_sig24 3
    logic [23:0] hm_r; logic signed [11:0] he_r, De_r; logic hz_r;
    dly #(.W(24), .N(T_R - T_X)) d_hr (.clk(clk), .d(hm_c), .q(hm_r));
    dly #(.W(12), .N(T_R - T_X)) d_her (.clk(clk), .d(he_c), .q(he_r));
    dly #(.W(12), .N(T_R - T_X)) d_der (.clk(clk), .d(De), .q(De_r));
    dly #(.W(1),  .N(T_R - T_X)) d_hzr (.clk(clk), .d(hz_c), .q(hz_r));
    // ---- 6: q = x^n * R, then a = c * q ----------------------------------------------------------
    logic signed [49:0] pq;
    mulp #(.A(25), .B(25), .STAGES(ML)) u_q (.clk(clk), .a($signed({1'b0, hm_r})), .b($signed({1'b0, Rm})), .p(pq));
    logic signed [11:0] qe0; logic qz;
    // 1/D = Rraw 2^-FR 2^-(De+23) and Rraw = Rm 2^sR, so q = hm Rm 2^(he + sR - FR - De - 23)
    dly #(.W(12), .N(ML)) d_qe (.clk(clk), .d(12'(he_r - De_r + 12'(sR) - 12'(lane_model_pkg::FR) - 12'd23)), .q(qe0));
    dly #(.W(1),  .N(ML)) d_qz (.clk(clk), .d(hz_r), .q(qz));
    logic [23:0] qm; logic signed [11:0] qe; logic qz2;
    always_ff @(posedge clk) begin
        if (pq[47]) begin qm <= pq[47:24]; qe <= qe0 + 24; end
        else        begin qm <= pq[46:23]; qe <= qe0 + 23; end
        qz2 <= qz;
    end
    localparam int T_Q = T_R + ML + 1;
    dly #(.W(24), .N(T_Q)) d_cm (.clk(clk), .d(c_m), .q(c_md));
    dly #(.W(12), .N(T_Q)) d_ce (.clk(clk), .d(c_e), .q(c_ed));
    logic signed [49:0] pa;
    mulp #(.A(25), .B(25), .STAGES(ML)) u_a (.clk(clk), .a($signed({1'b0, qm})), .b($signed({1'b0, c_md})), .p(pa));
    logic signed [11:0] ae0; logic az;
    dly #(.W(12), .N(ML)) d_ae (.clk(clk), .d(12'(qe + c_ed)), .q(ae0));
    dly #(.W(1),  .N(ML)) d_az (.clk(clk), .d(qz2), .q(az));
    always_ff @(posedge clk) begin
        if (pa[47]) begin a_m <= pa[47:24]; a_e <= ae0 + 24; end
        else        begin a_m <= pa[46:23]; a_e <= ae0 + 23; end
        a_zero <= az;
    end
endmodule
