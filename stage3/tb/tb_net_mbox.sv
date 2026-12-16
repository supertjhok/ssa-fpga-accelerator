// ssa_net_mbox: UDP write / read / info requests, a bad range, a foreign port, back-pressure on the
// reply stream, and the ARM's 32-bit port on the same memory. Run: stage3/tb/run_tb_net.sh
`timescale 1ns/1ps
module tb_net_mbox;
    logic nclk = 0, clk = 0, nrst = 1;
    always #3.2 nclk = ~nclk;            // 156.25 MHz
    always #2.5 clk = ~clk;              // 200 MHz

    logic rx_hdr_valid = 0, rx_hdr_ready;
    logic [31:0] rx_src_ip = 32'hA9FE_F101;
    logic [15:0] rx_src_port = 16'd50000, rx_dst_port = 16'd1234;
    logic [63:0] rx_tdata; logic rx_tvalid = 0, rx_tready, rx_tlast;
    logic tx_hdr_valid, tx_hdr_ready = 0;
    logic [31:0] tx_dst_ip; logic [15:0] tx_src_port, tx_dst_port;
    logic [63:0] tx_tdata; logic [7:0] tx_tkeep; logic tx_tvalid, tx_tready = 0, tx_tlast;
    logic mb_we = 0, mb_re = 0; logic [15:0] mb_addr; logic [31:0] mb_wdata, mb_rdata; logic mb_rvalid;
    logic [31:0] n_req;
    int errors = 0;

    ssa_net_mbox #(.IMAGE_ID(32'h55A1_0A10), .L(10), .M(16), .N(16)) dut (.*);

    logic [63:0] rq[$], rp[$];
    // send one datagram (header, then payload words)
    task automatic send(input logic [15:0] port);
        @(posedge nclk); rx_dst_port <= port; rx_hdr_valid <= 1;
        do @(posedge nclk); while (!rx_hdr_ready);
        rx_hdr_valid <= 0;
`ifdef MBOX_DEBUG
        foreach (rq[i]) if (i < 3) $display("rq[%0d]=%h", i, rq[i]);
`endif
        for (int i = 0; i < rq.size(); ++i) begin
            rx_tdata <= rq[i]; rx_tlast <= i == rq.size() - 1; rx_tvalid <= 1;
            do @(posedge nclk); while (!rx_tready);
        end
        rx_tvalid <= 0;
    endtask
    // collect one reply, with a random ready
    task automatic recv();
        rp = {};
        tx_hdr_ready <= 1;
        do @(posedge nclk); while (!tx_hdr_valid);
        tx_hdr_ready <= 0;
        if (tx_dst_ip != 32'hA9FE_F101 || tx_dst_port != 16'd50000 || tx_src_port != 16'd1234) begin
            $display("ERR reply header ip %h port %0d src %0d", tx_dst_ip, tx_dst_port, tx_src_port); errors++;
        end
        forever begin
            tx_tready <= $urandom_range(0, 3) != 0;
            @(posedge nclk);
            if (tx_tvalid && tx_tready) begin
                rp.push_back(tx_tdata);
                if (tx_tlast) break;
            end
        end
        tx_tready <= 0;
    endtask
    function automatic logic [63:0] w0(input logic [7:0] op, input logic [31:0] seq);
        return {seq, 8'h00, op, 16'h55A5};
    endfunction
    function automatic logic [63:0] w1(input logic [31:0] addr, input logic [31:0] len);
        return {len, addr};
    endfunction
    task automatic check(input string what, input logic [63:0] got, input logic [63:0] exp);
        if (got !== exp) begin $display("ERR %s: %h, expected %h", what, got, exp); errors++; end
    endtask

    task automatic arm_write(input logic [15:0] a, input logic [31:0] d);
        @(posedge clk); mb_addr <= a; mb_wdata <= d; mb_we <= 1;
        @(posedge clk); mb_we <= 0;
    endtask
    task automatic arm_read(input logic [15:0] a, output logic [31:0] d);
        @(posedge clk); mb_addr <= a; mb_re <= 1;
        @(posedge clk); mb_re <= 0;
        do @(posedge clk); while (!mb_rvalid);
        d = mb_rdata;
    endtask

    initial begin
        logic [31:0] d;
        repeat (10) @(posedge nclk); nrst <= 0; repeat (5) @(posedge nclk);

        // INFO
        rq = '{w0(3, 7), 64'h0};
        fork send(1234); recv(); join
        check("info w0", rp[0], {32'd7, 8'h00, 8'h83, 16'h55A5});
        check("info a", rp[2], {32'd262144, 32'h55A1_0A10});
        check("info b", rp[3], {32'd16 | (32'd16 << 16), 32'd10});
        check("info len", rp.size(), 4);

        // WRITE 40 words at 0x2000
        rq = '{w0(1, 8), w1(32'h2000, 32'd320)};
        for (int i = 0; i < 40; ++i) rq.push_back({32'hC0DE0000 + i, 32'h1000 + i});
        fork send(1234); recv(); join
        check("write w0", rp[0], {32'd8, 8'h00, 8'h81, 16'h55A5});
        check("write len", rp.size(), 2);

        // READ them back
        rq = '{w0(2, 9), w1(32'h2000, 32'd320)};
        fork send(1234); recv(); join
        check("read len", rp.size(), 42);
        for (int i = 0; i < 40; ++i) check($sformatf("read %0d", i), rp[2 + i], {32'hC0DE0000 + i, 32'h1000 + i});

        // the ARM sees them (32-bit word address = byte >> 2), and writes back
        arm_read(16'h0800, d); check("arm lo", d, 32'h1000);
        arm_read(16'h0801, d); check("arm hi", d, 32'hC0DE0000);
        arm_read(16'h0803, d); check("arm hi 1", d, 32'hC0DE0001);
        arm_write(16'h0802, 32'hAAAA5555);
        rq = '{w0(2, 10), w1(32'h2000, 32'd16)};
        fork send(1234); recv(); join
        check("arm write lo", rp[3], {32'hC0DE0001, 32'hAAAA5555});

        // out of range: nothing returned, status 1
        rq = '{w0(2, 11), w1(32'h3FFF8, 32'd16)};
        fork send(1234); recv(); join
        check("bad w0", rp[0], {32'd11, 8'h01, 8'h82, 16'h55A5});
        check("bad len", rp.size(), 2);

        // another port: dropped, then a normal request still works
        rq = '{w0(3, 12), 64'h0, 64'h1};
        send(9999);
        rq = '{w0(3, 13), 64'h0};
        fork send(1234); recv(); join
        check("after drop", rp[0], {32'd13, 8'h00, 8'h83, 16'h55A5});

        // a large read (8 KiB)
        rq = '{w0(1, 14), w1(32'h10000, 32'd8192)};
        for (int i = 0; i < 1024; ++i) rq.push_back(64'(i) * 64'h9E3779B97F4A7C15);
        fork send(1234); recv(); join
        rq = '{w0(2, 15), w1(32'h10000, 32'd8192)};
        fork send(1234); recv(); join
        check("big len", rp.size(), 1026);
        for (int i = 0; i < 1024; ++i) if (rp[2 + i] !== 64'(i) * 64'h9E3779B97F4A7C15) begin
            $display("ERR big %0d", i); errors++; break;
        end
        check("requests", n_req, 8);
        if (errors) $display("FAIL %0d errors", errors); else $display("PASS");
        $finish;
    end
    initial begin #20ms $display("FAIL timeout"); $finish; end
endmodule
