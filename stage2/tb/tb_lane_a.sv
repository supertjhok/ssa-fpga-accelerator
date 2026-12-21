// Testbench: load every slot (counts X0, RNG stream from tb_init.hex), run until all slots are done,
// dump each slot in the C copy's `traj` format:
//   index events t_final stalls trunc0 neg ovf absorbed gapx x_0 .. x_{N-1}
// Inputs: tb_init.hex, tb_first.txt (stream index of slot 0); output rtl_traj.txt. Plusargs can
// override (+init= +out= +maxcycles=), but Windows .bat wrappers split arguments at '='.
`timescale 1ns/1ps
module tb_lane_a;
    import lane_model_pkg::*;
    logic clk = 0;
    always #2.5 clk = ~clk;

    logic run = 0, ld_we = 0;
    logic [5:0] ld_slot = 0, rd_slot = 0;
    logic [N*CB-1:0] ld_x, rd_x;
    logic [127:0] ld_rng;
    logic [63:0] rd_t;
    logic [167:0] rd_stats;
    logic rd_done, rd_absorbed, all_done;
    logic [MC-1:0] cfg_c [M];
    logic signed [9:0] cfg_ce [M];
    logic [1:0] cfg_rt [M];
    logic [7:0] cfg_ra [M], cfg_rb [M];
    logic ld_dwe = 0; logic [7:0] ld_daddr = 0; logic [N*8-1:0] ld_ddata;

    // timeline mode off; window 0's constants (CONFIG lanes read them from the window table)
    logic ct_we = 0; logic [7:0] ct_j = 0; logic [MC+9:0] ct_d = 0;
    lane_a dut (.clk, .run, .cfg_c, .cfg_ce, .cfg_rt, .cfg_ra, .cfg_rb, .ld_dwe, .ld_daddr, .ld_ddata, .cfg_ft(7'(FT_DEFAULT)), .cfg_tint(64'(TINT_DEFAULT)),
                .ld_we, .ld_slot, .ld_x, .ld_rng, .ld_keep(1'b0), .rd_slot, .gate(1'b1), .rf_mode(1'b0), .rf_x0('0), .rf_set(1'b0),
                .rf_n(32'd0), .rf_left(), .rec_valid(), .rec_slot(), .rec_absorbed(), .rec_x(), .rec_t(), .rec_stats(), .rd_x, .rd_t, .rd_stats, .rd_done, .rd_absorbed,
                .all_done,
                .tl_mode(1'b0), .cfg_g0(64'd0), .cfg_dg(64'd0), .cfg_gn(16'd0), .cfg_wrap0(9'd0),
                .cfg_trigger('0), .cfg_ramp('0),
                .ct_we, .ct_wa(9'd0), .ct_j, .ct_d, .dt_we(1'b0), .dt_wa(9'd0), .dt_d(66'd0),
                .rs_req(1'b0), .rs_slot(6'd0), .rs_ld(1'b0), .rs_x('0), .rs_busy(), .ra_set(1'b0), .ra_x('0), .ra_slot(), .ra_busy(), .rec_kind(), .rec_k(), .rd_paused());

    initial begin
        string init_f, out_f;
        int first, fd, rc;
        longint unsigned maxcycles, cyc, s0, s1, events;
        if (!$value$plusargs("init=%s", init_f)) init_f = "tb_init.hex";
        if (!$value$plusargs("out=%s", out_f)) out_f = "rtl_traj.txt";
        first = 0;                                  // index of slot 0's stream, from tb_first.txt
        fd = $fopen("tb_first.txt", "r");
        if (fd != 0) begin rc = $fscanf(fd, "%d", first); $fclose(fd); end
        if (!$value$plusargs("maxcycles=%d", maxcycles)) maxcycles = 64'd100000000;
        for (int j = 0; j < M; j++) begin
            cfg_c[j] = MC'(C_DEFAULT[j]);
            cfg_ce[j] = 10'(CE_DEFAULT[j]);
            cfg_rt[j] = 2'(RT[j]);
            cfg_ra[j] = 8'(RA[j]);
            cfg_rb[j] = 8'(RB[j]);
        end
        for (int i = 0; i < N; i++) ld_x[i*CB +: CB] = CB'(X0[i]);
        if (CONFIG) begin                              // stoichiometry table, window 0's constants
            repeat (2) @(posedge clk);
            for (int j = 0; j < M; j++) begin
                @(negedge clk);
                ct_we = 1; ct_j = 8'(j); ct_d = {10'(CE_DEFAULT[j]), MC'(C_DEFAULT[j])};
            end
            @(negedge clk) ct_we = 0;
            for (int j = 0; j < M; j++) begin
                @(negedge clk);
                ld_dwe = 1; ld_daddr = 8'(j);
                for (int i = 0; i < N; i++) ld_ddata[i*8 +: 8] = 8'(DELTA[j*N + i]);
            end
            @(negedge clk) ld_dwe = 0;
        end
        fd = $fopen(init_f, "r");
        if (fd == 0) $fatal(1, "cannot open %s", init_f);
        repeat (4) @(posedge clk);
        for (int k = 0; k < K_SLOTS; k++) begin
            rc = $fscanf(fd, "%h %h\n", s0, s1);
            if (rc != 2) $fatal(1, "tb_init.hex: line %0d", k);
            @(negedge clk);
            ld_we = 1; ld_slot = 6'(k); ld_rng = {s1, s0};
        end
        @(negedge clk) ld_we = 0;
        $fclose(fd);
        repeat (4) @(posedge clk);
        @(negedge clk) run = 1;
        cyc = 0;
        while (!all_done && cyc < maxcycles) begin
            @(posedge clk);
            cyc++;
        end
        @(negedge clk) run = 0;
        repeat (80) @(posedge clk);
        if (!all_done) $display("TIMEOUT after %0d cycles", cyc);
        fd = $fopen(out_f, "w");
        events = 0;
        for (int k = 0; k < K_SLOTS; k++) begin
            @(negedge clk) rd_slot = 6'(k);
            @(negedge clk);                             // readout is registered
            $fwrite(fd, "%0d %0d %0d %0d %0d %0d %0d %0d %0d", first + k, rd_stats[39:0], rd_t, rd_stats[71:40],
                    rd_stats[103:72], rd_stats[119:104], rd_stats[135:120], rd_absorbed, rd_stats[167:136]);
            for (int i = 0; i < N_REAL; i++) $fwrite(fd, " %0d", rd_x[i*CB +: CB]);
            $fwrite(fd, "\n");
            events += rd_stats[39:0];
        end
        $fclose(fd);
        $display("RESULT cycles=%0d events=%0d events_per_cycle=%f", cyc, events, real'(events) / real'(cyc));
        $finish;
    end
endmodule
