// Testbench for ssa_top: replays a bus program written by stage2/host.py (top_prog.txt) and prints
// every read to top_reads.txt as "addr data" (hex), and every mark as "M cycle".
`timescale 1ns/1ps
module tb_top;
    import lane_model_pkg::*;
    import ssa_regs::*;
    import tb_top_cfg::*;              // L, BP: written by stage2/sim_top.py

    logic clk = 0;
    always #2.5 clk = ~clk;
    logic rst = 1, bus_we = 0, bus_re = 0, bus_rvalid;
    logic [11:0] bus_addr = 0;
    logic [31:0] bus_wdata = 0, bus_rdata;
    longint unsigned cyc = 0;
    always @(posedge clk) cyc <= cyc + 1;

    ssa_top #(.L(L), .BP(BP)) dut (.clk, .rst, .bus_we, .bus_re, .bus_addr, .bus_wdata, .bus_rdata, .bus_rvalid);

    task automatic bus_write(input logic [11:0] a, input logic [31:0] d);
        @(negedge clk);
        bus_we = 1; bus_addr = a; bus_wdata = d;
        @(negedge clk);
        bus_we = 0;
    endtask

    task automatic bus_read(input logic [11:0] a, output logic [31:0] d);
        int n;
        @(negedge clk);
        bus_re = 1; bus_addr = a;
        @(negedge clk);
        bus_re = 0;
        n = 0;
        while (!bus_rvalid) begin
            @(negedge clk);
            if (++n > 100) $fatal(1, "no rvalid for read of %h", a);
        end
        d = bus_rdata;
    endtask

    initial begin
        int fi, fo, rc, nops;
        string op;
        logic [31:0] a, d, m, v, r;
        longint unsigned polls, maxpoll;
        maxpoll = 64'd200000000;
        fi = $fopen("top_prog.txt", "r");
        if (fi == 0) $fatal(1, "cannot open top_prog.txt");
        fo = $fopen("top_reads.txt", "w");
        repeat (8) @(posedge clk);
        @(negedge clk) rst = 0;
        repeat (4) @(posedge clk);
        nops = 0;
        while (!$feof(fi)) begin
            rc = $fscanf(fi, "%s", op);
            if (rc != 1) break;
            nops++;
            case (op)
                "W": begin rc = $fscanf(fi, "%h %h", a, d); bus_write(a[11:0], d); end
                "R": begin rc = $fscanf(fi, "%h", a); bus_read(a[11:0], r); $fwrite(fo, "%h %h\n", a[11:0], r); end
                "P": begin
                    rc = $fscanf(fi, "%h %h %h", a, m, v);
                    polls = 0;
                    do begin
                        bus_read(a[11:0], r);
                        if (++polls > maxpoll) $fatal(1, "poll of %h timed out", a);
                        if ((r & m) != v) repeat (32) @(posedge clk);
                    end while ((r & m) != v);
                end
                "N": begin rc = $fscanf(fi, "%h", a); repeat (a) @(posedge clk); end
                "M": $fwrite(fo, "M %0d\n", cyc);
                "Q": begin                      // drain the record FIFOs of the lanes in a mask (refill)
                    logic [31:0] dm, c, nw;
                    bit fin, got;
                    rc = $fscanf(fi, "%h %h", m, nw);
                    do begin
                        fin = 1; got = 0;
                        bus_read(A_DONE, dm);
                        for (int l = 0; l < L; l++) if (m[l]) begin
                            bus_write(A_RDSEL, 32'(l) << 8);
                            bus_read(A_REC_CNT, c);
                            if (c != 0) begin
                                got = 1;
                                $fwrite(fo, "REC %0d", l);
                                for (int w = 0; w < nw; w++) begin
                                    bus_read(A_REC + 12'(w), r);
                                    $fwrite(fo, " %h", r);
                                end
                                $fwrite(fo, "\n");
                                bus_write(A_REC_POP, 32'(l));
                            end else if (!dm[l]) fin = 0;
                        end
                    end while (!fin || got);
                end
                default: $fatal(1, "bad program op %s", op);
            endcase
        end
        $fclose(fi);
        $fclose(fo);
        $display("RESULT ops=%0d cycles=%0d", nops, cyc);
        $finish;
    end
endmodule
