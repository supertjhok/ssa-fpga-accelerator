// Testbench of the voxel-slot lane (stage2/rtl/voxel_lane.sv; driver stage2/sim_voxel.py).
// Commands, one per line "op addr data" (addr, data hex):
//   0-4, 6, 7  the diffusion unit's configuration, as in tb_diffuse.sv (6: job RNG, global job index)
//   9   window addr <- {wrap, pause, length 64}
//   10  load slot addr: data = {rng {s1, s0} 128, counts N*CB}
//   11  scalar addr <- data: 0 nbar, 1 wrap0, 2 g0, 3 dg, 4 gn, 5 division masks (4 x N)
//   13  barrier kind of window addr <- {div, nh 2} (default 3: the half-step rule)
//   12  run until every slot is done
// Window constants and the stoichiometry come from lane_model_pkg (both windows: the model's constants).
// Output: "rec slot kind k t x stats absorbed" per record, then "vx bar dcycles draws cycles" and
// "r j state" for every diffusion job.
`timescale 1ns/1ps
`default_nettype none
module tb_voxel #(parameter int S = 4, C = 24, NT = 32, parameter string CMD = "cmd.txt",
                  parameter string OUT = "out.txt");
    import lane_model_pkg::*;
    logic clk = 0;
    always #2.5 clk = ~clk;

    logic run = 0, ld_we = 0;
    logic [5:0] ld_slot = 0, rd_slot = 0;
    logic [N*CB-1:0] ld_x, rd_x;
    logic [127:0] ld_rng;
    logic [63:0] rd_t;
    logic [167:0] rd_stats;
    logic rd_done, rd_absorbed, all_done, rd_paused;
    logic [MC-1:0] cfg_c [M];
    logic signed [9:0] cfg_ce [M];
    logic [1:0] cfg_rt [M];
    logic [7:0] cfg_ra [M], cfg_rb [M];
    logic ld_dwe = 0; logic [7:0] ld_daddr = 0; logic [N*8-1:0] ld_ddata;
    logic ct_we = 0; logic [8:0] ct_wa = 0; logic [7:0] ct_j = 0; logic [MC+9:0] ct_d = 0;
    logic dt_we = 0; logic [8:0] dt_wa = 0; logic [65:0] dt_d = 0;
    logic [63:0] g0 = '1, dg = 0; logic [15:0] gn = 0, nbar = 0; logic [8:0] wrap0 = 0;
    logic rec_valid, rec_absorbed; logic [5:0] rec_slot; logic [N*CB-1:0] rec_x; logic [63:0] rec_t;
    logic [167:0] rec_stats; logic [1:0] rec_kind; logic [15:0] rec_k;
    // diffusion configuration
    logic [N-1:0] hop = '0;
    logic [4*N-1:0] dmask = '0;
    logic wk_we = 0; logic [8:0] wk_wa = 0; logic [8:0] wk_wd = 0;
    logic nb_we = 0, lm_we = 0, sm_we = 0, tp_we = 0, ta_we = 0, rl_we = 0;
    logic [5:0] nb_wa; logic [41:0] nb_wd;
    logic [10:0] lm_wa; logic [6:0] lm_wd;
    logic [2:0] sm_wa; logic [6:0] sm_wd;
    logic [6:0] tp_wa; logic [82:0] tp_wd;
    logic [$clog2(NT)+8:0] ta_wa; logic [32:0] ta_wd;
    logic [10:0] rl_wa, r_ra = 0; logic [127:0] rl_wd, r_rd;
    logic [15:0] vx_bar; logic [31:0] vx_dcycles, vx_draws;

    // with NETLIST, voxel_lane is the adapter around the synthesized netlist: pass the parameters anyway
    voxel_lane #(.S(S), .C(C), .NT(NT)) dut (
        .clk, .run, .gate(1'b1), .rf_mode(1'b0), .rf_x0('0), .rf_set(1'b0), .rf_n(32'd0), .rf_left(),
        .rec_valid, .rec_slot, .rec_absorbed, .rec_x, .rec_t, .rec_stats,
        .cfg_c, .cfg_ce, .cfg_rt, .cfg_ra, .cfg_rb, .cfg_ft(7'(FT_DEFAULT)), .cfg_tint(64'(TINT_DEFAULT)),
        .ld_we, .ld_slot, .ld_x, .ld_rng, .ld_keep(1'b0), .ld_dwe, .ld_daddr, .ld_ddata,
        .rd_slot, .rd_x, .rd_t, .rd_stats, .rd_done, .rd_absorbed, .all_done,
        .tl_mode(1'b1), .cfg_g0(g0), .cfg_dg(dg), .cfg_gn(gn), .cfg_wrap0(wrap0),
        .ct_we, .ct_wa, .ct_j, .ct_d, .dt_we, .dt_wa, .dt_d,
        .rs_req(1'b0), .rs_slot(6'd0), .rs_ld(1'b0), .rs_x('0), .rs_busy(), .rec_kind, .rec_k, .rd_paused,
        .vx_mode(1'b1), .cfg_nbar(nbar), .cfg_hop(hop), .cfg_div(dmask), .wk_we, .wk_wa, .wk_wd,
        .nb_we, .nb_wa, .nb_wd, .lm_we, .lm_wa, .lm_wd, .sm_we, .sm_wa, .sm_wd, .tp_we, .tp_wa, .tp_wd,
        .ta_we, .ta_wa, .ta_wd, .rl_we, .rl_wa, .rl_wd, .r_ra, .r_rd, .vx_bar, .vx_dcycles, .vx_draws, .vx_err());

    integer fd, fo, op, k;
    longint unsigned cyc;
    logic [511:0] a, d;
    always @(negedge clk)
        if (rec_valid && fo != 0)
            $fdisplay(fo, "rec %0d %0d %0d %0d %h %h %0d", rec_slot, rec_kind, rec_k, rec_t, rec_x, rec_stats, rec_absorbed);
    initial begin #50ms; $fatal(1, "timeout"); end
`ifndef NETLIST
    // progress (stdout): barrier state every 200,000 cycles while running
    longint unsigned mon = 0;
    always @(posedge clk) if (run) begin
        mon++;
        if (mon % 200000 == 0)
            $display("cycle %0d: state %0d paused-records %0d barriers %0d paused %h ra_busy %0d done %h", mon, dut.vs,
                     dut.npause, vx_bar, dut.u_lane.paused, dut.ra_busy, dut.u_lane.done);
    end
`endif
    initial begin
        fo = 0;
        for (int j = 0; j < M; j++) begin
            cfg_c[j] = MC'(C_DEFAULT[j]); cfg_ce[j] = 10'(CE_DEFAULT[j]);
            cfg_rt[j] = 2'(RT[j]); cfg_ra[j] = 8'(RA[j]); cfg_rb[j] = 8'(RB[j]);
        end
        repeat (2) @(posedge clk);
        for (int w = 0; w < 2; w++)                           // both windows: the model's constants
            for (int j = 0; j < M; j++) begin
                @(negedge clk);
                ct_we = 1; ct_wa = 9'(w); ct_j = 8'(j); ct_d = {10'(CE_DEFAULT[j]), MC'(C_DEFAULT[j])};
            end
        @(negedge clk) ct_we = 0;
        for (int j = 0; j < M; j++) begin
            @(negedge clk);
            ld_dwe = 1; ld_daddr = 8'(j);
            for (int i = 0; i < N; i++) ld_ddata[i*8 +: 8] = 8'(DELTA[j*N + i]);
        end
        @(negedge clk) ld_dwe = 0;
        fd = $fopen(CMD, "r");
        fo = $fopen(OUT, "w");
        if (fd == 0 || fo == 0) $fatal(1, "cannot open the command or output file");
        while ($fscanf(fd, "%d %h %h", op, a, d) == 3) begin
            if (op == 12) begin
                repeat (4) @(posedge clk);
                @(negedge clk) run = 1;
                cyc = 0;
                while (!all_done) begin @(posedge clk); cyc++; end
                @(negedge clk) run = 0;
                repeat (80) @(posedge clk);
                $fdisplay(fo, "vx %0d %0d %0d %0d", vx_bar, vx_dcycles, vx_draws, cyc);
            end else begin
                @(negedge clk);
                case (op)
                    0: begin nb_we = 1; nb_wa = a; nb_wd = d; end
                    1: begin lm_we = 1; lm_wa = a; lm_wd = d; end
                    2: begin sm_we = 1; sm_wa = a; sm_wd = d; end
                    3: begin tp_we = 1; tp_wa = a; tp_wd = d; end
                    4: begin ta_we = 1; ta_wa = a; ta_wd = d; end
                    6: begin rl_we = 1; rl_wa = a; rl_wd = d; end
                    7: hop = d;
                    13: begin wk_we = 1; wk_wa = a; wk_wd = d; end
                    9: begin dt_we = 1; dt_wa = a; dt_d = d; end
                    10: begin ld_we = 1; ld_slot = a; ld_x = d[N*CB-1:0]; ld_rng = d[N*CB +: 128]; end
                    11: case (a)
                            0: nbar = d; 1: wrap0 = d; 2: g0 = d; 3: dg = d; 4: gn = d; 5: dmask = d;
                            default: $fatal(1, "bad scalar %0d", a);
                        endcase
                    default: $fatal(1, "bad command %0d", op);
                endcase
                @(negedge clk);
                {nb_we, lm_we, sm_we, tp_we, ta_we, rl_we, dt_we, ld_we, wk_we} = '0;
            end
        end
        for (k = 0; k < K_SLOTS * N; k++) begin
            @(negedge clk) r_ra = k;
            #1 $fdisplay(fo, "r %0d %h", k, r_rd);
        end
        $fclose(fo);
        $finish;
    end
endmodule
`default_nettype wire
