// GP0 driver. A single unpinned channel exercises replay.
`timescale 1ns/1ps
module tb_lane_b_ddr;
`ifdef DDR_AUTO
    localparam bit AUTO=1;
`else
    localparam bit AUTO=0;
`endif
    bit clk, rst=1, bus_re, bus_we;
    logic [11:0] bus_addr;
    logic [31:0] bus_wdata, expected;
    wire [31:0] bus_rdata;
    wire bus_rvalid;
    lane_b_ddr #(.AUTO(AUTO!=0)) dut (.*);
    always #2.5 clk = !clk;
    integer f, op, addr, line_no=0, cold=0, refreshes=0;
    logic [31:0] payload [6];
    logic [31:0] status, masks, field;
    task automatic wr(input int a, input logic [31:0] data);
        bus_addr=a; bus_wdata=data; bus_we=1;
        @(negedge clk);
        bus_we=0;
        repeat (6) @(negedge clk);
    endtask
    task automatic rd(input int a, output logic [31:0] val);
        bus_addr=a; bus_re=1;
        @(negedge clk);
        bus_re=0;
        while (!bus_rvalid) @(negedge clk);
        val=bus_rdata;
        repeat (2) @(negedge clk);
    endtask
    task automatic wait_idle;
        do rd(1,status); while (status[0]);
        if (status[2]) $fatal(1,"fault at line %d",line_no);
    endtask
    initial begin
        #20000000;
        $fatal(1,"timeout at line %d",line_no);
    end
    initial begin
        f=$fopen("program.txt","r");
        repeat(5) @(negedge clk);
        rst=0;
        while ($fscanf(f,"%d %h %h",op,addr,expected)==3) begin
            line_no++;
            if (op==0) wr(addr,expected);
            else if (op==3) payload[addr]=expected;
            else begin
                if (op==2) begin
                    wait_idle();
                    while (status[3]) begin
                        rd(2,masks);
                        for (int i=0;i<16;i++) if (masks[16+i]) begin
                            rd(65+4*i,field);
                            if (field[22:16]!=4) $fatal(1,"wrong cold block");
                            if (AUTO) begin
                                rd(28,field);
                                if (field[4]) begin
                                    wr(25,32767);
                                    rd(26,payload[4]);
                                    rd(27,payload[5]);
                                    wr(26,4);
                                    rd(28,field);
                                    if (field[4]) $fatal(1,"stale flag persisted");
                                    refreshes++;
                                end
                            end
                            for (int j=0;j<6;j++) wr(16+j,payload[j]);
                            wr(12,i);
                            wait_idle();
                            cold++;
                        end
                        wr(11,0);
                        wait_idle();
                    end
                end
                rd(addr,field);
                if (field !== expected)
                    $fatal(1,"line %d read %h expected %h got %h",line_no,addr,expected,field);
            end
        end
        if (AUTO && !refreshes) $fatal(1,"no cold refreshes");
        if (!cold) $fatal(1,"no cold cases");
        $display("PASS DDR proposal transactions %d cold replays %d refreshes %d",line_no,cold,refreshes);
        $finish;
    end
endmodule
