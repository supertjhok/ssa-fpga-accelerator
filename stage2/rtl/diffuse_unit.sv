// Diffusion unit of the voxel-slot lane (docs/voxel_lane.md): one Strang half step of operator-split RDME
// on NV voxels x NS species, bit-exact with stage1/ssa_model/diffuse.py `half_step`.
//
// Only species that hop have jobs: with H of them and rank r of species i among them (hs[r] = i), job
// j = v*H + r belongs to sampler j mod S (S a power of two). Each sampler runs its jobs through C
// contexts that issue round-robin, one operation per cycle into one pipeline of fixed latency:
//   LOAD    start a job: its count, neighbours and RNG state come in, nothing is drawn;
//   ALIAS   one chunk draw: Bin(c, p) for c <= 16 by a 32-column alias table;
//   NORMAL  one normal draw (the integer normal approximation of the specification).
// The return stage (the only writer of a context) adds the result to the BIN in progress and moves the job
// along: leavers, then the splits among the neighbours in direction order; at the end of a job it writes
// the job's six directional flows (one write per flow bank) and its RNG state. A context's result is
// back before its next turn (RET < C), so there are no hazards.
// Merge: x'[v][i] = x[v][i] - sum_d out_d[v][i] + sum_d out_{opp d}[nb_d(v)][i] for the hopping species,
// min(NS, S) of them per cycle; the others are copied.
//
// Memories are written through registered we/wa/wd signals only (the Vivado write-every-cycle trap,
// stage2/check_ram_we.tcl).
`default_nettype none

module dsampler
    import diffuse_pkg::*;
#(
    parameter int NV = 64, NS = 3, CB = 17, S = 4, SI = 0, C = 32, NT = 32, HM = NS
) (
    input  wire               clk,
    input  wire               go,              // pulse: start the draw phase (job pointer to 0)
    input  wire [2:0]         bank,            // leave map for this half step
    input  wire               thin,            // a division's thin pass (held through the pass; see diffuse_unit)
    output logic              idle,            // no job left, every context idle, pipeline empty
    // shared configuration (broadcast writes)
    input  wire  [4:0]        cfg_nh,          // H: species that hop
    input  wire  [4*NS-1:0]   cfg_hs,          // hs[r]: the species of rank r (r < H)
    input  wire               nb_we, input wire [5:0] nb_wa, input wire [41:0] nb_wd,   // 6 x {valid, voxel}
    input  wire               lm_we, input wire [10:0] lm_wa, input wire [6:0] lm_wd,    // leave map [bank*256+i*16+m]
    input  wire               sm_we, input wire [2:0] sm_wa, input wire [6:0] sm_wd,    // split map [r]
    input  wire               tp_we, input wire [6:0] tp_wa, input wire [82:0] tp_wd,   // {nn 18, v 32, p 33}
    // alias tables (in diffuse_unit, one block RAM per sampler pair): address out, registered entry back
    output logic [$clog2(NT)+8:0] tb_ra,
    input  wire  [32:0]       tb_rd,
    // counts (x replica, broadcast writes)
    input  wire               x_we, input wire [5:0] x_wa, input wire [NS*CB-1:0] x_wd,
    // RNG states of this sampler's jobs (local index), load and readback
    input  wire               r_we, input wire [9:0] r_wa, input wire [127:0] r_wd,
    input  wire  [9:0]        r_ra, output logic [127:0] r_rd,
    // flow banks: port A (own job) and port B (one address per direction bank)
    input  wire  [9:0]        fa_ra,
    output logic [6*CB-1:0]   fa_rd,
    input  wire  [6*10-1:0]   fb_ra,
    output logic [6*CB-1:0]   fb_rd,
    output logic [31:0]       n_draws,
    output logic [31:0]       n_normal
);
    import ssa_fn::*;
    localparam int NJ  = NV * HM;                          // HM: at most this many species hop
    localparam int JD  = (NJ + S - 1) / S;                 // jobs of this sampler (upper bound)
    localparam int TW  = $clog2(NT);
    localparam int LN  = 18;                               // normal path latency (stage after issue I2)
    localparam int RET = LN + 3;                           // cycle (after I0) of the return stage
    if (RET + 2 > C) begin : g_chk
        $error("C=%0d contexts: the context write (cycle %0d) must precede the next turn", C, RET + 1);
    end
    localparam logic [1:0] OP_NOP = 0, OP_LOAD = 1, OP_ALIAS = 2, OP_NORM = 3;

    typedef struct packed {
        logic             busy;
        logic             split;      // 0: drawing the leavers; 1: drawing a split
        logic [9:0]       jl;         // local job index
        logic [3:0]       i;          // species
        logic [2:0]       m;          // neighbours
        logic [5:0]       nbv;        // valid directions
        logic [2:0]       u;          // splits done
        logic [2:0]       dc;         // direction of the current split target
        logic [CB-1:0]    nd;         // count of the BIN in progress
        logic [CB-1:0]    left;       // items not yet drawn (chunked BIN)
        logic [CB-1:0]    acc;        // partial sum (chunked BIN)
        logic [CB-1:0]    rem;        // leavers not yet assigned
        logic [CB-1:0]    ra;         // rem - acc (a split BIN): its end needs one subtraction, not two
        logic [6:0]       t;          // table of the BIN in progress
        logic [6*CB-1:0]  fl;         // flows by direction
        logic [127:0]     rng;
    } ctx_t;
    localparam int CW = $bits(ctx_t);

    // ---- configuration copies -----------------------------------------------------------------
    logic [41:0]  nbt [NV];
    (* ram_style = "block" *) logic [6:0] lmap [2048];
    logic [6:0]   smap [8];
    logic [82:0]  tpar [NT];
    logic [NS*CB-1:0] xr [NV];
    logic [127:0] rmem [JD];
    always_ff @(posedge clk) begin
        if (nb_we) nbt[nb_wa] <= nb_wd;
        if (lm_we) lmap[lm_wa] <= lm_wd;
        if (sm_we) smap[sm_wa] <= sm_wd;
        if (tp_we) tpar[tp_wa[TW-1:0]] <= tp_wd;
        if (x_we) xr[x_wa] <= x_wd;
    end
    // RNG memory: one write port (configuration or job end, never at once: configuration only while idle)
    logic         rj_we;
    logic [9:0]   rj_wa;
    logic [127:0] rj_wd;
    always_ff @(posedge clk) if (r_we || rj_we) rmem[r_we ? r_wa : rj_wa] <= r_we ? r_wd : rj_wd;
    assign r_rd = rmem[r_ra];

    // ---- contexts ------------------------------------------------------------------------------
    ctx_t        cmem [C];
    initial for (int c = 0; c < C; c++) cmem[c] = '0;
    logic        c_we;
    logic [4:0]  c_wa;
    ctx_t        c_wd;
    always_ff @(posedge clk) if (c_we) cmem[c_wa] <= c_wd;
    logic [4:0]  cc;                                       // issue pointer
    logic        running = 1'b0;
    logic [10:0] jp;                                       // next local job

    // ---- I0: read the context; take a job if it is idle ----------------------------------------
    ctx_t        c0;
    assign c0 = cmem[cc];
    // the next job j = jp S + SI as (voxel, rank) counters, advanced by S per job (no division on the
    // path from the job pointer to the count read), and the rank's species
    logic        jl_r = 1'b0;                              // a job is left
    logic [6:0]  jv;                                       // 7 bits: it reaches NV = 64 at the end
    logic [4:0]  jr;                                       // rank
    logic [3:0]  ji;                                       // species hs[jr]
    wire         jobs_left = running && jl_r;
    logic [6:0]  jv_n, jv_0;
    logic [4:0]  jr_n, jr_0;
    // A step of S jobs is S div H voxels and S mod H ranks (functions of H alone); rank + S mod H < 2 H,
    // so a step wraps the rank at most once
    logic [6:0]  st_dv;
    logic [4:0]  st_dr;
    logic [5:0]  jr_s;
    always_comb begin
        st_dv = '0; st_dr = 5'(S);
        for (int q = 0; q < S; q++) if (st_dr >= cfg_nh) begin st_dr = st_dr - cfg_nh; st_dv = st_dv + 7'd1; end
        jr_s = 6'(jr) + 6'(st_dr);
        if (jr_s >= 6'(cfg_nh)) begin jr_n = 5'(jr_s - 6'(cfg_nh)); jv_n = jv + st_dv + 7'd1; end
        else begin jr_n = 5'(jr_s); jv_n = jv + st_dv; end
        jv_0 = '0; jr_0 = 5'(SI);
        for (int q = 0; q < S; q++) if (jr_0 >= cfg_nh) begin jr_0 = jr_0 - cfg_nh; jv_0 = jv_0 + 7'd1; end
    end
    function automatic logic [3:0] hs_of(input logic [4*NS-1:0] hs, input logic [4:0] r);
        hs_of = '0;
        for (int q = 0; q < NS; q++) if (r == 5'(q)) hs_of = hs[q * 4 +: 4];
    endfunction
    logic [1:0]  op1 = 2'd0;
    ctx_t        k1;                                       // context (or the loaded job, for LOAD)
    logic [4:0]  cid1;
    logic [CB-1:0] n1;
    always_ff @(posedge clk) begin
        cid1 <= cc;
        if (!running) begin
            op1 <= OP_NOP;
        end else if (!c0.busy) begin
            op1 <= jobs_left ? OP_LOAD : OP_NOP;
            k1 <= '0;
            k1.jl <= 10'(jp);
            k1.i <= ji;
            k1.nbv <= thin ? 6'd1                 // thin: one "neighbour", so one draw and no split
                           : {nbt[jv[5:0]][41], nbt[jv[5:0]][34], nbt[jv[5:0]][27], nbt[jv[5:0]][20], nbt[jv[5:0]][13], nbt[jv[5:0]][6]};
            k1.rng <= rmem[10'(jp)];
            n1 <= xr[jv[5:0]][ji * CB +: CB];
        end else begin
            op1 <= OP_ALIAS;                                // decided in I1 (ALIAS or NORMAL)
            k1 <= c0;
        end
    end
    always_ff @(posedge clk) begin
        if (go) begin
            running <= 1'b1; jp <= '0; cc <= '0;
            jv <= jv_0; jr <= jr_0; ji <= hs_of(cfg_hs, jr_0); jl_r <= (cfg_nh != 0) && (int'(jv_0) < NV);
        end else if (running) begin
            cc <= (cc == 5'(C - 1)) ? 5'd0 : cc + 5'd1;
            if (!c0.busy && jobs_left) begin
                jp <= jp + 11'd1;
                jv <= jv_n; jr <= jr_n; ji <= hs_of(cfg_hs, jr_n);
                jl_r <= (int'(jv_n) < NV);
            end
            if (!jobs_left && idle) running <= 1'b0;
        end
    end

    // ---- I1: operation, table parameters, RNG output -------------------------------------------
    function automatic logic [63:0] rotl64(input logic [63:0] v, input int k);
        rotl64 = (v << k) | (v >> (64 - k));
    endfunction
    logic [1:0]   op2 = 2'd0;
    ctx_t         k2;
    logic [4:0]   cid2, row2;
    logic [CB-1:0] n2;
    logic [32:0]  p2;
    logic [31:0]  vf2;
    logic [63:0]  s05;                                     // s0 * 5
    logic [127:0] rnew2;
    wire  [82:0]  tp1 = tpar[k1.t[TW-1:0]];
    always_ff @(posedge clk) begin
        cid2 <= cid1; k2 <= k1; n2 <= n1;
        p2 <= tp1[32:0]; vf2 <= tp1[64:33];
        if (op1 == OP_ALIAS) op2 <= ({1'b0, k1.nd} < tp1[82:65]) ? OP_ALIAS : OP_NORM;
        else op2 <= op1;
        row2 <= (k1.left >= CB'(16)) ? 5'd16 : 5'(k1.left);
        s05 <= k1.rng[63:0] + (k1.rng[63:0] << 2);
        rnew2 <= xoro_next_state(k1.rng);
    end
    // I2: u = top 32 bits of rotl(s0 * 5, 7) * 9
    logic [1:0]   op3;
    logic [31:0]  u3;
    logic [63:0]  r7;
    assign r7 = rotl64(s05, 7);
    wire  [63:0]  out2 = r7 + (r7 << 3);
    always_ff @(posedge clk) begin
        op3 <= op2;
        u3 <= out2[63:32];
    end
    // values that wait for the return stage
    logic [1:0]   op_r;
    ctx_t         k_r;
    logic [4:0]   cid_r, row_r;
    logic [CB-1:0] n_r;
    logic [127:0] rnew_r;
    logic [1:0]   op_sr [LN + 1];                          // the operation: a shift register with a defined start
    initial for (int q = 0; q <= LN; q++) op_sr[q] = 2'd0;
    always_ff @(posedge clk) begin
        op_sr[0] <= op2;
        for (int q = 1; q <= LN; q++) op_sr[q] <= op_sr[q - 1];
    end
    assign op_r = op_sr[LN];
    dly #(.W(CW),  .N(LN + 1)) d_k   (.clk(clk), .d(k2),    .q(k_r));
    function automatic logic [2:0] first_dir(input logic [5:0] nbv, input logic [2:0] after, input logic any);
        first_dir = 3'd7;
        for (int d = 5; d >= 0; d--) if (nbv[d] && (!any || 3'(d) > after)) first_dir = 3'(d);
    endfunction
    // what the return stage needs from the context alone, computed here and delayed with it: neighbour
    // count, the first and the next split direction, the next split index, whether that split is the
    // last, and the tables (leave table at LOAD, split tables)
    typedef struct packed {
        logic [2:0] mc;          // neighbours
        logic [2:0] dc0, dcn;    // first split direction; the one after dc
        logic [2:0] un;          // u + 1
        logic       last0, lastn;// the first / the next split is the last (its share is the remainder)
        logic [6:0] lt, t0, tn;  // leave table (LOAD); split tables for the first / the next split
        logic       lhz, rahz;   // left, ra < 32: an alias chunk's row / draw decides (left == row, ra == ka)
        logic       acc0;        // acc == 0: K = acc + ka is 0 iff ka is (K <= n, so the sum cannot wrap)
    } pre_t;
    pre_t pre2, pre_r;
    // The table reads (lmap, smap) go through a register of their own (I2 -> I3), then a delay one stage
    // shorter. An asynchronous read straight into the delay line is simulated right but synthesized wrong:
    // Vivado 2026.1 folds the line's first stage into a block RAM output register and constant
    // propagation then removes the whole cone (pre_r = 0: every LOAD ends, nothing is drawn; found on the
    // board, reproduced by synthesizing dsampler alone).
    logic [6:0]  lt3, t03, tn3;
    logic [20:0] tabs_r;
    always_comb begin
        pre2 = '0;
        pre2.mc = 3'($countones(k2.nbv));
        pre2.dc0 = first_dir(k2.nbv, 3'd0, 1'b0);
        pre2.dcn = first_dir(k2.nbv, k2.dc, 1'b1);
        pre2.un = k2.u + 3'd1;
        pre2.last0 = (pre2.mc == 3'd1);
        pre2.lastn = (pre2.mc - pre2.un == 3'd1);
        pre2.lhz = (k2.left >> 5) == '0;
        pre2.rahz = (k2.ra >> 5) == '0;
        pre2.acc0 = k2.acc == '0;
    end
    always_ff @(posedge clk) begin
        lt3 <= lmap[{(thin ? 3'd0 : bank), k2.i, thin, pre2.mc}];               // thin: the division table at {i, 1, 1}
        t03 <= smap[pre2.mc];
        tn3 <= smap[pre2.mc - pre2.un];
    end
    pre_t pre_c;                                           // the context-only fields, delayed
    dly #(.W($bits(pre_t)), .N(LN + 1)) d_pre (.clk(clk), .d(pre2), .q(pre_c));
    dly #(.W(21), .N(LN)) d_tab (.clk(clk), .d({lt3, t03, tn3}), .q(tabs_r));
    always_comb begin
        pre_r = pre_c;
        {pre_r.lt, pre_r.t0, pre_r.tn} = tabs_r;
    end
    dly #(.W(5),   .N(LN + 1)) d_cid (.clk(clk), .d(cid2),  .q(cid_r));
    dly #(.W(5),   .N(LN + 1)) d_row (.clk(clk), .d(row2),  .q(row_r));
    dly #(.W(CB),  .N(LN + 1)) d_n   (.clk(clk), .d(n2),    .q(n_r));
    dly #(.W(128), .N(LN + 1)) d_rn  (.clk(clk), .d(rnew2), .q(rnew_r));
    // operands of the datapaths, aligned to I2 (u3)
    logic [CB-1:0] nd3;
    logic [32:0]   p3;
    logic [31:0]   vf3;
    logic [6:0]    t3;
    logic [4:0]    row3;
    always_ff @(posedge clk) begin
        nd3 <= k2.nd; p3 <= p2; vf3 <= vf2; t3 <= k2.t; row3 <= row2;
    end

    // ---- alias path: a3 address -> a5 entry (the shared RAM's read register is a4) -> result at a6 --
    logic [32:0] ent5;
    logic [4:0]  col4, col5;
    logic [26:0] f4, f5;
    assign tb_ra = {t3[TW-1:0], 4'(row3 - 5'd1), u3[31:27]};
    always_ff @(posedge clk) begin
        col4 <= u3[31:27]; f4 <= u3[26:0];
        ent5 <= tb_rd; col5 <= col4; f5 <= f4;
    end
    wire [4:0] ka5 = ({1'b0, f5} < ent5[32:5]) ? col5 : ent5[4:0];
    logic [4:0] ka_r;
    dly #(.W(5), .N(LN - 2)) d_ka (.clk(clk), .d(ka5), .q(ka_r));

    // ---- normal path ----------------------------------------------------------------------------
    // N1-N2: z table at j and j+1
    logic [9:0]  j3;
    assign j3 = u3[31:22];
    logic signed [27:0] za1, zb1, za2, zb2;
    logic [16:0] w1, w2;
    always_ff @(posedge clk) begin
        za1 <= ZT[j3]; zb1 <= ZT[11'(j3) + 11'd1]; w1 <= {u3[21:6], 1'b1};   // 2w + 1
        za2 <= za1; zb2 <= zb1; w2 <= w1;
    end
    // N3: dz
    logic signed [27:0] dz3, za3;
    logic [16:0] w3;
    always_ff @(posedge clk) begin dz3 <= zb2 - za2; za3 <= za2; w3 <= w2; end
    // N4-N6: dz * (2w + 1)
    logic signed [45:0] zm6;
    mulp #(.A(28), .B(18), .STAGES(3)) u_zm (.clk(clk), .a(dz3), .b($signed({1'b0, w3})), .p(zm6));
    logic signed [27:0] za6;
    dly #(.W(28), .N(3)) d_za (.clk(clk), .d(za3), .q(za6));
    // N7: z
    logic signed [28:0] z7;
    always_ff @(posedge clk) z7 <= 29'(za6) + 29'(zm6 >>> 17);
    // s2 = n * v_fix: N1-N3
    logic signed [50:0] s2p;
    mulp #(.A(18), .B(33), .STAGES(3)) u_s2 (.clk(clk), .a($signed({1'b0, nd3})), .b($signed({1'b0, vf3})), .p(s2p));
    wire [48:0] s2_3 = 49'(s2p);
    // N4: bit length, N5: even shift, N6: normalised f
    logic [48:0] s2_4, s2_5;
    logic [6:0]  bl4;
    logic signed [7:0] sh5;
    always_ff @(posedge clk) begin
        s2_4 <= s2_3; bl4 <= 7'(bitlen64(64'(s2_3)));
        s2_5 <= s2_4; sh5 <= (8'(bl4) - 8'sd24) + ((8'(bl4) - 8'sd24) & 8'sd1);
    end
    logic [23:0] f6;
    logic signed [7:0] sh6;
    logic        zero6;
    always_ff @(posedge clk) begin
        f6 <= (sh5 >= 0) ? 24'(s2_5 >> sh5) : 24'(s2_5 << (-sh5));
        sh6 <= sh5; zero6 <= (s2_5 == 0);
    end
    // N7: SQ at a, a+1
    logic [16:0] sqa7, sqb7;
    logic [15:0] lo7;
    logic signed [7:0] sh7;
    logic        zero7;
    always_ff @(posedge clk) begin
        sqa7 <= SQ[f6[23:16]]; sqb7 <= SQ[9'(f6[23:16]) + 9'd1]; lo7 <= f6[15:0]; sh7 <= sh6; zero7 <= zero6;
    end
    // N8: difference; N9-N10: times lo; N11: r; N12: shifted
    logic [9:0]  dq8;
    logic [16:0] sqa8;
    logic [15:0] lo8;
    always_ff @(posedge clk) begin dq8 <= 10'(sqb7 - sqa7); sqa8 <= sqa7; lo8 <= lo7; end
    logic [25:0] dl10, dl9;
    always_ff @(posedge clk) begin dl9 <= dq8 * lo8; dl10 <= dl9; end
    logic [16:0] sqa10, sqa9;
    always_ff @(posedge clk) begin sqa9 <= sqa8; sqa10 <= sqa9; end
    logic signed [7:0] sh10;
    logic        zero10;
    dly #(.W(9), .N(3)) d_sh (.clk(clk), .d({zero7, sh7}), .q({zero10, sh10}));
    logic [17:0] r11;
    logic signed [7:0] sh11;
    logic        zero11;
    always_ff @(posedge clk) begin r11 <= 18'(sqa10) + 18'(dl10 >> 16); sh11 <= sh10; zero11 <= zero10; end
    logic [31:0] sg12;
    always_ff @(posedge clk) begin
        if (zero11) sg12 <= '0;
        else if (sh11 >= 0) sg12 <= 32'(r11) << (sh11 >>> 1);
        else sg12 <= 32'(r11) >> ((-sh11) >>> 1);
    end
    // mu = n * p_fix: N1-N3, then to N12
    logic signed [51:0] mup;
    mulp #(.A(18), .B(34), .STAGES(3)) u_mu (.clk(clk), .a($signed({1'b0, nd3})), .b($signed({1'b0, p3})), .p(mup));
    logic [49:0] mu12;
    dly #(.W(50), .N(9)) d_mu (.clk(clk), .d(50'(mup)), .q(mu12));
    logic signed [28:0] z12;
    dly #(.W(29), .N(5)) d_z (.clk(clk), .d(z7), .q(z12));
    // N13-N16: z * sigma
    logic signed [61:0] zs16;
    mulp #(.A(29), .B(33), .STAGES(4)) u_zs (.clk(clk), .a(z12), .b($signed({1'b0, sg12})), .p(zs16));
    logic [49:0] mu16;
    dly #(.W(50), .N(4)) d_mu2 (.clk(clk), .d(mu12), .q(mu16));
    logic [CB-1:0] n16, n17;
    dly #(.W(CB), .N(16)) d_nd (.clk(clk), .d(nd3), .q(n16));
    // N17: sum; N18: k clamped
    logic signed [63:0] acc17;
    always_ff @(posedge clk) begin
        acc17 <= $signed({2'b00, mu16, 12'd0}) + 64'(zs16) + (64'sd1 <<< 43);
        n17 <= n16;
    end
    wire signed [19:0] kk17 = 20'(acc17 >>> 44);
    logic [CB-1:0] kn18;
    always_ff @(posedge clk) begin
        if (kk17 < 0) kn18 <= '0;
        else if (kk17 > $signed({3'b000, n17})) kn18 <= n17;
        else kn18 <= CB'(kk17);
    end
    // at LN after I2 the normal result is kn18 (I2 + 18 = return stage input)

    // ---- return stage --------------------------------------------------------------------------
    ctx_t        nx;
    logic        jend;
    logic [CB-1:0] K;
    logic        bin_done, kz, remz;
    always_comb begin
        // K == 0 and, in a split, rem == 0, without the carry chains (exact: see pre_t)
        kz = (op_r == OP_ALIAS) ? (pre_r.acc0 && ka_r == 5'd0) : (kn18 == '0);
        remz = (op_r == OP_ALIAS) ? (pre_r.rahz && k_r.ra[4:0] == ka_r) : (k_r.rem == kn18);
        nx = k_r;
        jend = 1'b0;
        bin_done = 1'b0;
        K = '0;
        case (op_r)
            OP_LOAD: begin
                nx.busy = 1'b1;
                nx.m = pre_r.mc;
                if (n_r == 0 || pre_r.mc == 0) begin
                    jend = 1'b1;
                end else begin
                    nx.split = 1'b0; nx.nd = n_r; nx.left = n_r; nx.acc = '0;
                    nx.t = pre_r.lt;
                end
            end
            OP_ALIAS: begin
                nx.rng = rnew_r;
                if (pre_r.lhz && k_r.left[4:0] == row_r) begin bin_done = 1'b1; K = k_r.acc + CB'(ka_r); end
                else begin
                    nx.acc = k_r.acc + CB'(ka_r); nx.left = k_r.left - CB'(row_r); nx.ra = k_r.ra - CB'(ka_r);
                end
            end
            OP_NORM: begin
                nx.rng = rnew_r;
                bin_done = 1'b1; K = kn18;
            end
            default: ;
        endcase
        if (bin_done) begin
            logic [CB-1:0] rem;
            logic [2:0]    u, dc;
            logic [6:0]    tt;
            logic          go_split, last;
            go_split = 1'b0;
            rem = '0; u = '0; dc = '0; tt = '0; last = 1'b0;
            if (!k_r.split) begin
                if (kz) jend = 1'b1;
                else begin rem = K; u = 3'd0; dc = pre_r.dc0; last = pre_r.last0; tt = pre_r.t0; go_split = 1'b1; end
            end else begin
                nx.fl[k_r.dc * CB +: CB] = K;
                rem = (op_r == OP_ALIAS) ? k_r.ra - CB'(ka_r) : k_r.rem - K;   // = rem - K either way
                u = pre_r.un; dc = pre_r.dcn; last = pre_r.lastn; tt = pre_r.tn; go_split = 1'b1;
            end
            if (go_split) begin
                if (last) begin
                    nx.fl[dc * CB +: CB] = rem; jend = 1'b1;
                end else if (k_r.split && remz) begin               // (not split: rem = K, nonzero here)
                    jend = 1'b1;
                end else begin
                    nx.split = 1'b1; nx.nd = rem; nx.left = rem; nx.acc = '0; nx.rem = rem; nx.ra = rem; nx.u = u; nx.dc = dc;
                    nx.t = tt;
                end
            end
        end
        if (jend) nx.busy = 1'b0;
    end
    // writes: context, and at job end the RNG state and the six flows
    logic [CB-1:0] fbank [6][JD];
    logic          fw_we;
    logic [9:0]    fw_wa;
    logic [6*CB-1:0] fw_wd;
    always_ff @(posedge clk) begin
        c_we <= (op_r != OP_NOP); c_wa <= cid_r; c_wd <= nx;
        rj_we <= (op_r != OP_NOP) && jend; rj_wa <= k_r.jl; rj_wd <= nx.rng;
        fw_we <= (op_r != OP_NOP) && jend; fw_wa <= k_r.jl; fw_wd <= nx.fl;
    end
    for (genvar d = 0; d < 6; d++) begin : g_fb
        always_ff @(posedge clk) if (fw_we) fbank[d][fw_wa] <= fw_wd[d * CB +: CB];
        assign fa_rd[d * CB +: CB] = fbank[d][fa_ra];
        assign fb_rd[d * CB +: CB] = fbank[d][fb_ra[d * 10 +: 10]];
    end
    // context clear at go (all idle): done through the context write port, one per cycle, before go
    // (the unit's controller holds go until the contexts are cleared; see diffuse_unit)

    // ---- occupancy and counters -----------------------------------------------------------------
    // idle: no job left, no operation in flight, no context busy (a busy context between its return and
    // its next turn has nothing in flight, so the busy bits are kept here too, updated at the return)
    logic [C-1:0] busyv = '0;
    logic [5:0]   pend = '0;
    always_ff @(posedge clk) begin
        if (op_r != OP_NOP) busyv[cid_r] <= nx.busy;
        pend <= pend + 6'(op1 != OP_NOP) - 6'(op_r != OP_NOP);
        if (go) begin n_draws <= '0; n_normal <= '0; end
        else if (op_r == OP_ALIAS) n_draws <= n_draws + 1;
        else if (op_r == OP_NORM) begin n_draws <= n_draws + 1; n_normal <= n_normal + 1; end
    end
    assign idle = !jobs_left && (busyv == '0) && (pend == '0);
endmodule


module diffuse_unit
    import diffuse_pkg::*;
#(
    parameter int NV = 64, NS = 3, CB = 17, S = 4, C = 24, NT = 32,
    parameter int HM = NS                                // the most species that may hop (sizes the job memories)
) (
    input  wire               clk,
    input  wire               start,           // pulse: one half step
    output logic              busy,
    output logic              done,            // pulse at the end of the half step
    input  wire  [NS-1:0]     cfg_hop,         // the jobs' species (a thin pass: the species it divides)
    input  wire [2:0]         bank,            // leave map for this half step
    input  wire               thin,            // a division's thin pass: L = BIN(n, lmap[{i, 1, 1}]) per job,
                                               //   x' = x - L (no split, no inflow); set before start, held to done
    input  wire               nb_we, input wire [5:0] nb_wa, input wire [41:0] nb_wd,
    input  wire               lm_we, input wire [10:0] lm_wa, input wire [6:0] lm_wd,
    input  wire               sm_we, input wire [2:0] sm_wa, input wire [6:0] sm_wd,
    input  wire               tp_we, input wire [6:0] tp_wa, input wire [82:0] tp_wd,
    input  wire               ta_we, input wire [$clog2(NT)+8:0] ta_wa, input wire [32:0] ta_wd,
    input  wire               xl_we, input wire [5:0] xl_wa, input wire [NS*CB-1:0] xl_wd,   // load counts
    input  wire  [5:0]        x_ra,  output logic [NS*CB-1:0] x_rd,                             // read counts
    input  wire               rl_we, input wire [10:0] rl_wa, input wire [127:0] rl_wd,       // job RNG (global j)
    input  wire  [10:0]       r_ra,  output logic [127:0] r_rd,
    output logic [31:0]       cycles,          // of the last half step
    output logic [31:0]       draws,
    output logic [31:0]       normals,
    output logic              hop_err          // more species hop than HM: the unit must not be started
);
    localparam int SB = $clog2(S);
    localparam int P  = (HM < S) ? HM : S;               // species merged per cycle
    if ((1 << SB) != S) begin : g_chk_s
        $error("S must be a power of two");
    end
    // counts: master copy here, replicas in the samplers (broadcast writes)
    logic [NS*CB-1:0] xm [NV];
    logic             x_we;
    logic [5:0]       x_wa;
    logic [NS*CB-1:0] x_wd;
    always_ff @(posedge clk) if (x_we) xm[x_wa] <= x_wd;
    assign x_rd = xm[x_ra];
    logic [41:0] nbt [NV];
    always_ff @(posedge clk) if (nb_we) nbt[nb_wa] <= nb_wd;
    // the hopping species in rank order (from the static hop mask, registered)
    logic [4:0]      hn = '0;
    logic [4*NS-1:0] hs = '0;
    always_ff @(posedge clk) begin
        automatic logic [4:0] c = '0;
        for (int i = 0; i < NS; i++) if (cfg_hop[i]) begin hs[int'(c) * 4 +: 4] <= 4'(i); c = c + 5'd1; end
        hn <= c;
    end
    assign hop_err = (hn > 5'(HM));

    // phases
    typedef enum logic [2:0] {IDLE, CLR, DRAW, MERGE, FIN} ph_t;
    ph_t ph;
    logic [S-1:0] sidle;
    logic        go;
    logic [5:0]  clr;
    logic [5:0]  mv;                                  // merge voxel
    logic [4:0]  mi;                                  // merge rank
    logic        mrun;
    logic [3:0]  mdrain;

    // flow reads for the merge
    logic [9:0]       fa_ra [S];
    logic [6*CB-1:0]  fa_rd [S];
    logic [6*10-1:0]  fb_ra [S];
    logic [6*CB-1:0]  fb_rd [S];
    logic [127:0]     rr_rd [S];
    logic [31:0]      nd_s [S], nn_s [S];
    // alias tables: one block RAM per sampler pair; port A takes the configuration writes (only while idle)
    // and sampler 2k's reads, port B sampler 2k+1's reads
    localparam int TW = $clog2(NT);
    logic [TW+8:0] tb_ra [S];
    logic [32:0]   tb_rd [S];
    for (genvar k = 0; k < S / 2; k++) begin : g_tab
        (* ram_style = "block" *) logic [32:0] tab [NT * 512];
        wire  [TW+8:0] aa = ta_we ? ta_wa : tb_ra[2 * k];
        logic [32:0]   ra, rb;
        always_ff @(posedge clk) begin
            if (ta_we) tab[aa] <= ta_wd;
            ra <= tab[aa];
        end
        always_ff @(posedge clk) rb <= tab[tb_ra[2 * k + 1]];
        assign tb_rd[2 * k] = ra;
        assign tb_rd[2 * k + 1] = rb;
    end
    if (S < 2) begin : g_chk_s2
        $error("S must be at least 2 (samplers share alias-table RAMs in pairs)");
    end
    for (genvar s = 0; s < S; s++) begin : g_s
        dsampler #(.NV(NV), .NS(NS), .CB(CB), .S(S), .SI(s), .C(C), .NT(NT), .HM(HM)) u_s (
            .clk(clk), .go(go), .bank(bank), .thin(thin), .idle(sidle[s]), .cfg_nh(hn), .cfg_hs(hs),
            .nb_we(nb_we), .nb_wa(nb_wa), .nb_wd(nb_wd), .lm_we(lm_we), .lm_wa(lm_wa), .lm_wd(lm_wd),
            .sm_we(sm_we), .sm_wa(sm_wa), .sm_wd(sm_wd), .tp_we(tp_we), .tp_wa(tp_wa), .tp_wd(tp_wd),
            .tb_ra(tb_ra[s]), .tb_rd(tb_rd[s]),
            .x_we(x_we), .x_wa(x_wa), .x_wd(x_wd),
            .r_we(rl_we && (rl_wa[SB-1:0] == SB'(s))), .r_wa(10'(rl_wa >> SB)), .r_wd(rl_wd),
            .r_ra(10'(r_ra >> SB)), .r_rd(rr_rd[s]),
            .fa_ra(fa_ra[s]), .fa_rd(fa_rd[s]), .fb_ra(fb_ra[s]), .fb_rd(fb_rd[s]),
            .n_draws(nd_s[s]), .n_normal(nn_s[s]));
    end
    assign r_rd = rr_rd[r_ra[SB-1:0]];

    // ---- merge pipeline: MA table read, MB job bases, M0 addresses, M1 reads, M2 sums and new counts --
    // In rank space: lanes p = 0..P-1 take ranks r = mi + p < H, P = min(NS, S) per cycle. Their jobs
    // v H + r differ by less than S, so they sit in different samplers, and so do their neighbours' jobs
    // w H + r: no two lanes read the same bank. Species that do not hop are copied.
    logic        va, vb;
    logic [5:0]  mva, mvb;
    logic [4:0]  mia, mib;
    logic [41:0] nba;
    logic [10:0] mba;                                 // v H
    logic [10:0] nbh [6];                             // nb_d(v) H
    logic [5:0]  nvb;
    logic [10:0] mbase;                               // mv H, kept by the controller
    logic [10:0] jb;                                  // mv H + mi (the first lane's job), with vb
    logic [P-1:0] lvb;                                // lanes in use (rank < H), with vb
    always_ff @(posedge clk) begin
        va <= mrun; mva <= mv; mia <= mi; nba <= nbt[mv]; mba <= mbase;
        vb <= va; mvb <= mva; mib <= mia;
        jb <= mba + 11'(mia);
        for (int p = 0; p < P; p++) lvb[p] <= (5'(mia) + 5'(p) < hn);
        for (int d = 0; d < 6; d++) begin
            nbh[d] <= 11'(nba[d * 7 +: 6]) * 11'(hn);
            nvb[d] <= nba[d * 7 + 6];
        end
    end
    // M0
    logic [10:0] j0 [P];
    logic [10:0] jn0 [P][6];
    logic [P-1:0] lv0;
    always_comb begin
        for (int p = 0; p < P; p++) begin
            lv0[p] = lvb[p];
            j0[p] = jb + 11'(p);
            for (int d = 0; d < 6; d++) jn0[p][d] = nbh[d] + 11'(mib) + 11'(p);
        end
    end
    // bank addresses: sampler s serves the lane whose job is in s (port A), and for direction bank e the lane
    // whose neighbour in direction e ^ 1 has its job in s (the inflow from that side)
    always_comb begin
        for (int q = 0; q < S; q++) begin
            fa_ra[q] = '0;
            fb_ra[q] = '0;
            for (int p = 0; p < P; p++) begin
                if (lv0[p] && j0[p][SB-1:0] == SB'(q)) fa_ra[q] = 10'(j0[p] >> SB);
                for (int e = 0; e < 6; e++)
                    if (lv0[p] && jn0[p][e ^ 1][SB-1:0] == SB'(q)) fb_ra[q][e * 10 +: 10] = 10'(jn0[p][e ^ 1] >> SB);
            end
        end
    end
    logic [CB-1:0] own1 [P][6], inn1 [P][6];
    logic [NS*CB-1:0] xw1;
    logic          v1, last1;
    logic [5:0]    mv1;
    logic [4:0]    mi1;
    logic [P-1:0]  lv1;
    logic [3:0]    sp1 [P];                           // the lanes' species
    wire  [NS*CB-1:0] xw0 = xm[mvb];
    always_ff @(posedge clk) begin
        v1 <= vb; mv1 <= mvb; mi1 <= mib; last1 <= (5'(mib) + 5'(P) >= hn); lv1 <= lv0;
        xw1 <= xw0;
        for (int p = 0; p < P; p++) begin
            sp1[p] <= hs[(int'(mib) + p) % NS * 4 +: 4];
            for (int d = 0; d < 6; d++) begin
                own1[p][d] <= fa_rd[j0[p][SB-1:0]][d * CB +: CB];
                inn1[p][d] <= (nvb[d] && !thin) ? fb_rd[jn0[p][d][SB-1:0]][(d ^ 1) * CB +: CB] : '0;
            end
        end
    end
    // M2: the sums, and each lane's old count (selected by species)
    logic [CB+2:0] out2 [P], in2 [P];
    logic [CB-1:0] c2 [P];
    logic [NS*CB-1:0] xw2;
    logic          v2, last2;
    logic [5:0]    mv2;
    logic [4:0]    mi2;
    logic [P-1:0]  lv2;
    logic [3:0]    sp2 [P];
    always_ff @(posedge clk) begin
        for (int p = 0; p < P; p++) begin
            out2[p] <= (CB+3)'(own1[p][0]) + own1[p][1] + own1[p][2] + own1[p][3] + own1[p][4] + own1[p][5];
            in2[p]  <= (CB+3)'(inn1[p][0]) + inn1[p][1] + inn1[p][2] + inn1[p][3] + inn1[p][4] + inn1[p][5];
            c2[p]   <= xw1[int'(sp1[p]) % NS * CB +: CB];
            sp2[p]  <= sp1[p];
        end
        xw2 <= xw1; v2 <= v1; last2 <= last1; mv2 <= mv1; mi2 <= mi1; lv2 <= lv1;
    end
    // M3: the new counts
    logic [CB-1:0] n3 [P];
    logic [NS*CB-1:0] xw3;
    logic          v3, last3;
    logic [5:0]    mv3;
    logic [4:0]    mi3;
    logic [P-1:0]  lv3;
    logic [3:0]    sp3 [P];
    always_ff @(posedge clk) begin
        for (int p = 0; p < P; p++) begin
            n3[p]  <= CB'(c2[p] - out2[p] + in2[p]);
            sp3[p] <= sp2[p];
        end
        xw3 <= xw2; v3 <= v2; last3 <= last2; mv3 <= mv2; mi3 <= mi2; lv3 <= lv2;
    end
    // the voxel's word: its old counts, each lane's species replaced (a decode per species field)
    logic [NS*CB-1:0] wacc;
    logic [NS*CB-1:0] wnext;
    always_comb begin
        wnext = (mi3 == 0) ? xw3 : wacc;
        for (int i = 0; i < NS; i++)
            for (int p = 0; p < P; p++)
                if (lv3[p] && sp3[p] == 4'(i)) wnext[i * CB +: CB] = n3[p];
    end
    always_ff @(posedge clk) begin
        if (v3) wacc <= wnext;
    end

    // x writes: load port while idle, merge write-back per voxel (registered)
    always_ff @(posedge clk) begin
        x_we <= 1'b0;
        if (xl_we) begin x_we <= 1'b1; x_wa <= xl_wa; x_wd <= xl_wd; end
        else if (v3 && last3) begin x_we <= 1'b1; x_wa <= mv3; x_wd <= wnext; end
    end

    // ---- control --------------------------------------------------------------------------------
    // The merge reads x[v] (all species) at M0 of species 0 of v... and writes x[v] two cycles after
    // its last species: the next voxel's reads are of other addresses, so no hazard.
    always_ff @(posedge clk) begin
        done <= 1'b0;
        go <= 1'b0;
        case (ph)
            IDLE: if (start) begin ph <= CLR; clr <= '0; cycles <= '0; end
            CLR: begin                                  // let the samplers' contexts settle idle
                cycles <= cycles + 1;
                ph <= DRAW; go <= 1'b1; clr <= '0;
            end
            DRAW: begin
                cycles <= cycles + 1;
                clr <= (clr == 6'd63) ? clr : clr + 6'd1;
                if (clr > 6'd4 && &sidle) begin ph <= MERGE; mv <= '0; mi <= '0; mbase <= '0; mrun <= 1'b1; end
            end
            MERGE: begin
                cycles <= cycles + 1;
                if (mrun) begin
                    if (5'(mi) + 5'(P) >= hn) begin
                        mi <= '0;
                        if (mv == 6'(NV - 1)) begin mrun <= 1'b0; mdrain <= 4'd7; end
                        else begin mv <= mv + 6'd1; mbase <= mbase + 11'(hn); end
                    end else mi <= mi + 5'(P);
                end else if (mdrain != 0) mdrain <= mdrain - 4'd1;
                else begin ph <= FIN; end
            end
            FIN: begin ph <= IDLE; done <= 1'b1; end
            default: ph <= IDLE;
        endcase
    end
    assign busy = (ph != IDLE);
    always_comb begin
        draws = '0; normals = '0;
        for (int s = 0; s < S; s++) begin draws += nd_s[s]; normals += nn_s[s]; end
    end
endmodule

`default_nettype wire
