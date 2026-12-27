// Testbench for ssa_top: replays a bus program written by stage2/host.py (top_prog.txt) and prints
// every read to top_reads.txt as "addr data" (hex), and every mark as "M cycle". The record DMA
// writes into an AXI slave memory model (random ready and response delays); op D consumes its ring
// as the ARM does (stage3/arm/ssarun.c). Op E (timeline mode, docs/board_tier1.md) does the same and
// answers every PAUSE record as the ARM does: it loads the slot's next entry of top_resume.txt
// ("lane slot count-words...", per slot in order: the counts after the ARM's actions, from the C
// copy) with RESUME.
`timescale 1ns/1ps
module tb_top;
    import lane_model_pkg::*;
    import ssa_regs::*;
    import tb_top_cfg::*;              // L, BP, VXMASK, NFT: written by stage2/sim_top.py (cfg_pkg)

    logic clk = 0;
    always #2.5 clk = ~clk;
    logic rst = 1, bus_we = 0, bus_re = 0, bus_rvalid;
    logic [11:0] bus_addr = 0;
    logic [31:0] bus_wdata = 0, bus_rdata;
    longint unsigned cyc = 0;
    always @(posedge clk) cyc <= cyc + 1;

    // ---- AXI slave memory model ----------------------------------------------------------------
    logic [31:0] m_awaddr; logic [7:0] m_awlen; logic [2:0] m_awsize, m_awprot; logic [1:0] m_awburst, m_bresp;
    logic [3:0] m_awcache; logic m_awvalid, m_awready = 0, m_wlast, m_wvalid, m_wready = 0, m_bvalid = 0, m_bready;
    logic [63:0] m_wdata; logic [7:0] m_wstrb;
    localparam int MB = 1 << 17;                   // model memory: 1 MiB (in beats), address mod 1 MiB
    logic [63:0] dmem [MB];
    int aq_a [16], aq_n [16], bq_t [16];
    int aq_h = 0, aq_t = 0, bq_h = 0, bq_t2 = 0, wbeat = 0;
    assign m_bresp = 2'b00;
    always @(posedge clk) begin
        if (m_awvalid && m_awready) begin
            if (m_awaddr[2:0] != 0 || m_awburst != 2'b01 || m_awsize != 3'd3) begin $display("FATAL: bad AW %h", m_awaddr); $finish; end
            if ((m_awaddr >> 7) != ((m_awaddr + 8 * m_awlen) >> 7)) begin $display("FATAL: burst crosses 128 B: %h len %0d", m_awaddr, m_awlen); $finish; end
            aq_a[aq_t % 16] = int'((m_awaddr >> 3) % MB); aq_n[aq_t % 16] = int'(m_awlen) + 1; aq_t = aq_t + 1;
        end
        if (m_wvalid && m_wready) begin
            if (m_wstrb != 8'hFF) begin $display("FATAL: wstrb"); $finish; end
            if (aq_h == aq_t) begin $display("FATAL: W beat without AW"); $finish; end
            dmem[(aq_a[aq_h % 16] + wbeat) % MB] = m_wdata;
            wbeat = wbeat + 1;
            if ((wbeat == aq_n[aq_h % 16]) != m_wlast) begin $display("FATAL: wlast at beat %0d of %0d", wbeat, aq_n[aq_h % 16]); $finish; end
            if (m_wlast) begin
                aq_h = aq_h + 1; wbeat = 0;
                bq_t[bq_t2 % 16] = int'(cyc) + 4 + int'($urandom % 40); bq_t2 = bq_t2 + 1;
            end
        end
        if (m_bvalid && m_bready) m_bvalid <= 1'b0;
        else if (!m_bvalid && bq_h != bq_t2 && int'(cyc) >= bq_t[bq_h % 16]) begin
            m_bvalid <= 1'b1; bq_h = bq_h + 1;
        end
        m_awready <= ($urandom % 4) != 0;
        m_wready <= aq_h != aq_t && ($urandom % 8) != 0;
    end

    ssa_top #(.L(L), .BP(BP), .VXMASK(VXMASK), .NFT(NFT)) dut (.clk, .rst, .bus_we, .bus_re, .bus_addr, .bus_wdata, .bus_rdata, .bus_rvalid,
        .m_awaddr, .m_awlen, .m_awsize, .m_awburst, .m_awcache, .m_awprot, .m_awvalid, .m_awready,
        .m_wdata, .m_wstrb, .m_wlast, .m_wvalid, .m_wready, .m_bresp, .m_bvalid, .m_bready);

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
            if (++n > 100) begin $display("FATAL: no rvalid for read of %h", a); $finish; end
        end
        d = bus_rdata;
    endtask

    initial begin
        int fi, fo, rc, nops;
        string op;
        logic [31:0] a, d, m, v, r;
        longint unsigned polls, maxpoll;
        // op D (declared here: xsim mis-ran this loop with the variables declared in the case item)
        int unsigned d_dm, d_st, d_wr, d_nw, d_base, d_lg, d_rdp, d_nb, d_rb, d_ba;
        logic [31:0] d_r;
        logic [63:0] d_bt;
        // op E
        localparam int NXW = (N * CB + 31) / 32;
        logic [31:0] rq [int][$];
        logic [31:0] e_w [64];
        int e_n, e_key, e_lane, e_slot, e_pauses;
        bit d_fin;
        maxpoll = 64'd200000000;
        e_pauses = 0;
        fi = $fopen("top_resume.txt", "r");
        if (fi != 0) begin
            while (!$feof(fi)) begin
                rc = $fscanf(fi, "%d %d", e_lane, e_slot);
                if (rc != 2) break;
                for (int i = 0; i < NXW; i++) begin rc = $fscanf(fi, "%h", d); rq[e_lane * 64 + e_slot].push_back(d); end
            end
            $fclose(fi);
        end
        fi = $fopen("top_prog.txt", "r");
        if (fi == 0) begin $display("FATAL: cannot open top_prog.txt"); $finish; end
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
                        if (++polls > maxpoll) begin $display("FATAL: poll of %h timed out", a); $finish; end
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
                "D": begin                      // consume the record DMA ring (copy), as ssarun.c does
                    rc = $fscanf(fi, "%h %h", m, d_nw);
                    d_nb = (d_nw + 1) / 2;
                    polls = 0;
                    bus_read(A_DMA_BASE, d_r); d_base = d_r;
                    bus_read(A_DMA_LOG2, d_r); d_lg = d_r;
                    bus_read(A_DMA_RD, d_r); d_rdp = d_r;
                    d_rb = 1 << (d_lg - 3);
                    if (d_rb > MB) begin $display("FATAL: ring of 2^%0d bytes is larger than the model memory", d_lg); $finish; end
                    do begin
                        bus_read(A_DONE, d_r); d_dm = d_r;
                        bus_read(A_DMA_ST, d_r); d_st = d_r;
                        bus_read(A_DMA_WR, d_r); d_wr = d_r;
                        d_fin = (d_dm & m) == m && d_st[0];
                        while (d_wr - d_rdp >= d_nb) begin
                            for (int b = 0; b < d_nb; b++) begin
                                d_ba = (d_base >> 3) + ((d_rdp + b) & (d_rb - 1));
                                d_bt = dmem[d_ba % MB];
                                if (b == 0) $fwrite(fo, "REC %0d", d_bt[15:12]);
                                $fwrite(fo, " %h", d_bt[31:0]);
                                if (2 * b + 1 < d_nw) $fwrite(fo, " %h", d_bt[63:32]);
                            end
                            $fwrite(fo, "\n");
                            d_rdp = d_rdp + d_nb;
                        end
                        bus_write(A_DMA_RD, d_rdp);
                        if (!d_fin) repeat (64) @(posedge clk);
                        if (++polls % 2000 == 0) begin
                            $display("D: cyc %0d done %h st %h wr %0d rd %0d", cyc, d_dm, d_st, d_wr, d_rdp);
                            $fflush(fo);
                        end
                        if (polls > 200000) begin $display("FATAL: D timed out"); $finish; end
                    end while (!(d_fin && d_rdp == d_wr));
                end
                "E": begin                      // DMA drain (copy) answering pauses with RESUME
                    rc = $fscanf(fi, "%h %h", m, d_nw);
                    d_nb = (d_nw + 1) / 2;
                    polls = 0;
                    bus_read(A_DMA_BASE, d_r); d_base = d_r;
                    bus_read(A_DMA_LOG2, d_r); d_lg = d_r;
                    bus_read(A_DMA_RD, d_r); d_rdp = d_r;
                    d_rb = 1 << (d_lg - 3);
                    do begin
                        bus_read(A_DONE, d_r); d_dm = d_r;
                        bus_read(A_DMA_ST, d_r); d_st = d_r;
                        bus_read(A_DMA_WR, d_r); d_wr = d_r;
                        d_fin = (d_dm & m) == m && d_st[0];
                        while (d_wr - d_rdp >= d_nb) begin
                            e_n = 0;
                            for (int b = 0; b < d_nb; b++) begin
                                d_ba = (d_base >> 3) + ((d_rdp + b) & (d_rb - 1));
                                d_bt = dmem[d_ba % MB];
                                e_w[e_n++] = d_bt[31:0];
                                if (2 * b + 1 < d_nw) e_w[e_n++] = d_bt[63:32];
                            end
                            e_lane = int'(e_w[0][15:12]);
                            $fwrite(fo, "REC %0d", e_lane);
                            for (int i = 0; i < e_n; i++) $fwrite(fo, " %h", e_w[i]);
                            $fwrite(fo, "\n");
                            d_rdp = d_rdp + d_nb;
                            if (e_w[0][10:9] == 2'd2) begin              // pause: resume with the ARM's counts
                                e_slot = int'(e_w[0][5:0]);
                                e_key = e_lane * 64 + e_slot;
                                if (rq[e_key].size() < NXW) begin $display("FATAL: no resume entry for lane %0d slot %0d", e_lane, e_slot); $finish; end
                                do bus_read(A_RSP, d_r); while (d_r[e_lane]);
                                bus_write(A_SEL, 32'(1) << e_lane);
                                for (int i = 0; i < NXW; i++) bus_write(A_STG_X + 12'(i), rq[e_key].pop_front());
                                bus_write(A_CMD, (32'(OP_RESUME) << 28) | 32'h100 | 32'(e_slot));
                                e_pauses++;
                            end
                        end
                        bus_write(A_DMA_RD, d_rdp);
                        if (!d_fin) repeat (64) @(posedge clk);
                        if (++polls % 2000 == 0) begin
                            $display("E: cyc %0d done %h st %h wr %0d rd %0d pauses %0d", cyc, d_dm, d_st, d_wr, d_rdp, e_pauses);
                            $fflush(fo);
                        end
                        if (polls > 400000) begin $display("FATAL: E timed out"); $finish; end
                    end while (!(d_fin && d_rdp == d_wr));
                    $fwrite(fo, "PAUSES %0d\n", e_pauses);
                end
                default: begin $display("FATAL: bad program op %s", op); $finish; end
            endcase
        end
        $fclose(fi);
        $fclose(fo);
        $display("RESULT ops=%0d cycles=%0d", nops, cyc);
        $finish;
    end
endmodule
