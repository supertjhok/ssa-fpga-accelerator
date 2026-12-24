// v38. Exercise the AXI source and tagged-line destination independently.
`timescale 1ns/1ps
module tb_w7_offset;
    bit clk=0, rst=1, wr, arready, rlast, rvalid, copied, copy_error;
    logic [11:0] addr;
    logic [31:0] value;
    logic [63:0] rdata;
    logic [1:0] rresp=0;
    wire [31:0] araddr;
    wire [7:0] arlen;
    wire [15:0] destination;
    wire [255:0] buffer_data;
    wire arvalid,rready,copy,loading,error;
    always #3 clk=~clk;

    lane_b_ddr_hp #(.MIG(1),.PIPE(1),.WIDE(1),.OFFSET(1)) dut (
        .clk,.rst,.wr,.addr,.value,.arready,.araddr,.arlen,.arvalid,
        .rdata,.rresp,.rlast,.rvalid,.rready,.copy,.destination,.buffer_data,
        .copied,.copy_error,.loading,.error,.request(1'b0),.rx(16'd0));

    task automatic put(input int regno, input logic [31:0] data);
        addr=regno; value=data; wr=1; @(negedge clk); wr=0;
    endtask

    task automatic clear;
        rst=1; @(negedge clk); rst=0;
    endtask

    task automatic bad(input int line,input int count,input int source);
        put(131,source);
        put(176,{line[15:0],count[15:0]});
        if (error!==1 || arvalid || copy || loading)
            $fatal(1,"invalid command accepted line=%d count=%d",line,count);
        clear();
    endtask

    task automatic transfer(input int regno,input int start,input int count,
                            input int line,input int source,input bit fail_ack);
        logic [255:0] expected;
        put(131,source);
        put(regno,{start[15:0],count[15:0]});
        for (int k=0;k<count;k++) begin
            repeat(2) begin
                if (error || !loading || arvalid!==1 || arlen!==3 || araddr!==source+32*k)
                    $fatal(1,"bad AXI burst %d at line %d",k,line);
                @(negedge clk);
            end
            arready=1; @(negedge clk); arready=0;
            for (int b=0;b<4;b++) begin
                rdata={source+32*k,b}; expected[b*64+:64]=rdata;
                rlast=b==3; rvalid=1;
                @(negedge clk);
                rvalid=0;
                if (b==2) @(negedge clk);
            end
            @(negedge clk);
            if (copy!==1 || destination!==line+k || buffer_data!==expected)
                $fatal(1,"wrong tagged line %d, expected %d",destination,line+k);
            repeat(3) begin
                @(negedge clk);
                if (copy || arvalid || !loading) $fatal(1,"advanced before acknowledgment");
            end
            copied=1; copy_error=fail_ack; @(negedge clk); copied=0; copy_error=0;
            if (fail_ack) break;
        end
        @(negedge clk);
        if (loading || error!==fail_ack) $fatal(1,"incorrect completion");
    endtask

    initial begin
        repeat(3) @(negedge clk); rst=0;
        transfer(176,0,1,0,'h2000,0);
        transfer(176,17,4,17,'h2fe0,0);
        transfer(176,30718,2,30718,'h4000,0);
        transfer(176,46080,3,46080,'h8000,0);
        transfer(176,64511,1,64511,'ha020,0);
        transfer(132,1,2,30720,'h2000,0);
        transfer(132,2,1,46080,'h2000,0);
        transfer(176,23,3,23,'h2020,1);
        clear();
        bad(0,0,0);
        bad(5,1,8);
        bad(30719,2,0);
        bad(30720,1,0);
        bad(46079,2,0);
        bad(64511,2,0);
        bad(64512,1,0);
        bad(65535,65535,0);
        $display("PASS addressed descriptor bursts, boundaries, stalls and failure handling");
        $finish;
    end
    initial #100000 $fatal(1,"offset test timeout");
endmodule
