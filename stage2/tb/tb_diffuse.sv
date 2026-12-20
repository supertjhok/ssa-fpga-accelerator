// Testbench of the diffusion unit (stage2/sim_diffuse.py): applies a command file, runs half steps, dumps
// the counts and every job's RNG state for the comparison with stage1/ssa_model/diffuse.py.
//   commands, one per line "op addr data" (addr, data hex): 0 neighbours, 1 leave map, 2 split map,
//   3 table parameters, 4 alias entry, 5 counts, 6 job RNG, 7 hop mask, 8 run addr half steps
`timescale 1ns/1ps
`default_nettype none
module tb_diffuse #(parameter int NV = 64, NS = 3, S = 4, C = 32, NT = 32, HM = NS, parameter string CMD = "cmd.txt",
                    parameter string OUT = "out.txt");
    localparam int CB = 17;
    logic clk = 0;
    always #2.5 clk = ~clk;
    logic start = 0;
    logic busy, done;
    logic [NS-1:0] hop = '0;
    logic nb_we = 0, lm_we = 0, sm_we = 0, tp_we = 0, ta_we = 0, xl_we = 0, rl_we = 0;
    // inputs start defined: the netlist propagates an X address pessimistically where the RTL does not
    logic [5:0] nb_wa = '0, xl_wa = '0, x_ra = '0;
    logic [41:0] nb_wd = '0;
    logic [10:0] lm_wa = '0; logic [6:0] lm_wd = '0;
    logic [2:0] sm_wa = '0; logic [6:0] sm_wd = '0;
    logic [6:0] tp_wa = '0; logic [82:0] tp_wd = '0;
    logic [$clog2(NT)+8:0] ta_wa = '0; logic [32:0] ta_wd = '0;
    logic [NS*CB-1:0] xl_wd = '0, x_rd;
    logic [10:0] rl_wa = '0, r_ra = '0; logic [127:0] rl_wd = '0, r_rd;
    logic [31:0] cycles, draws, normals;
    // with NETLIST, diffuse_unit is the adapter around the synthesized netlist: the parameters must still
    // be passed (they size its ports; left at their defaults, the netlist's upper hop bits would float)
    diffuse_unit #(.NV(NV), .NS(NS), .CB(CB), .S(S), .C(C), .NT(NT), .HM(HM)) dut (
        .clk(clk), .start(start), .busy(busy), .done(done), .cfg_hop(hop), .bank(3'd0), .thin(1'b0),
        .nb_we(nb_we), .nb_wa(nb_wa), .nb_wd(nb_wd), .lm_we(lm_we), .lm_wa(lm_wa), .lm_wd(lm_wd),
        .sm_we(sm_we), .sm_wa(sm_wa), .sm_wd(sm_wd), .tp_we(tp_we), .tp_wa(tp_wa), .tp_wd(tp_wd),
        .ta_we(ta_we), .ta_wa(ta_wa), .ta_wd(ta_wd), .xl_we(xl_we), .xl_wa(xl_wa), .xl_wd(xl_wd),
        .x_ra(x_ra), .x_rd(x_rd), .rl_we(rl_we), .rl_wa(rl_wa), .rl_wd(rl_wd), .r_ra(r_ra), .r_rd(r_rd),
        .cycles(cycles), .draws(draws), .normals(normals), .hop_err());
    integer fd, fo, op, k;
    initial begin #20ms; $fatal(1, "timeout: the half step never finished"); end
    logic [511:0] a, d;
    initial begin
        fd = $fopen(CMD, "r");
        fo = $fopen(OUT, "w");
        if (fd == 0 || fo == 0) $fatal(1, "cannot open the command or output file");
`ifdef NETLIST
        #200ns;                                   // the netlist ignores writes while glbl holds GSR (100 ns)
`endif
        repeat (4) @(posedge clk);
        while ($fscanf(fd, "%d %h %h", op, a, d) == 3) begin
            if (op == 8) begin
                for (k = 0; k < a; k++) begin
                    @(negedge clk) start = 1;
                    @(negedge clk) start = 0;
                    @(posedge done);
                    $fdisplay(fo, "step %0d cycles %0d draws %0d normals %0d", k, cycles, draws, normals);
                end
            end else begin
                @(negedge clk);
                case (op)
                    0: begin nb_we = 1; nb_wa = a; nb_wd = d; end
                    1: begin lm_we = 1; lm_wa = a; lm_wd = d; end
                    2: begin sm_we = 1; sm_wa = a; sm_wd = d; end
                    3: begin tp_we = 1; tp_wa = a; tp_wd = d; end
                    4: begin ta_we = 1; ta_wa = a; ta_wd = d; end
                    5: begin xl_we = 1; xl_wa = a; xl_wd = d; end
                    6: begin rl_we = 1; rl_wa = a; rl_wd = d; end
                    7: hop = d;
                    default: $fatal(1, "bad command %0d", op);
                endcase
                @(negedge clk);
                {nb_we, lm_we, sm_we, tp_we, ta_we, xl_we, rl_we} = '0;
            end
        end
        @(negedge clk);
        for (k = 0; k < NV; k++) begin x_ra = k; #1; $fdisplay(fo, "x %0d %h", k, x_rd); end
        for (k = 0; k < NV * NS; k++) begin r_ra = k; #1; $fdisplay(fo, "r %0d %h", k, r_rd); end
        $fclose(fo);
        $finish;
    end
endmodule
`default_nettype wire
