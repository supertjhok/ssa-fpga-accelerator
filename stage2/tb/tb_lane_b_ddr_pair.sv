`timescale 1ns/1ps
// Check exact boundaries at both levels, independently of the SSA RNG.
module tb_lane_b_ddr_pair;
`ifdef DDR_GUARD
    localparam bit GUARD=1;
`else
    localparam bit GUARD=0;
`endif
`ifdef DDR_COMPACT
    localparam bit COMPACT=1;
`else
    localparam bit COMPACT=0;
`endif
`ifdef DDR_II2
    localparam bit II2=1;
`else
    localparam bit II2=0;
`endif
`ifdef DDR_BURST
    localparam bit BURST=1;
`else
    localparam bit BURST=0;
`endif
`ifdef DDR_QUAD
    localparam bit QUAD=1;
`else
    localparam bit QUAD=0;
`endif
    logic clk=0,rst=1,load=0,launch=0,patch=0;
    always #2.5 clk = ~clk;
    logic [11:0] addr;
    logic [31:0] value;
    logic [63:0] data,delta,residual;
    logic [18:0] leaf;
    wire [15:0] rx,lookup;
    wire [63:0] selected;
    wire [3:0] result_slot;
    wire request,fault,can_start;
    logic [63:0] memory[0:65535];
    logic [511:0] pipeline[4];
    always_ff @(posedge clk) begin
        pipeline[0] <= {memory[lookup+7],memory[lookup+6],memory[lookup+5],memory[lookup+4],memory[lookup+3],memory[lookup+2],memory[lookup+1],memory[lookup]};
        for (int i=1;i<=3;i++) pipeline[i] <= pipeline[i-1];
    end
    lane_b_ddr_cold #(.PIPE(1),.WIDE(1),.PAIR(1),.QUAD(QUAD),.BURST(BURST),.II2(II2),.COMPACT(COMPACT),.GUARD(GUARD)) dut (
        .clk,.rst,.load,.addr,.value,.data,.patch,.leaf,.delta,.launch,.init(1'b0),
        .entry({7'd127,residual}),.missed(16'h8000),.can_start,.request,.rx,.lookup,
        .mass(pipeline[3][63:0]),.mass_odd(pipeline[3][127:64]),.mass_high(pipeline[3][255:128]),.mass_upper(pipeline[3][511:256]),.selected,.result_slot,
        .fault,.hist_addr(7'd127),.histogram(),.slot(),.reserve());
    task automatic check(input logic [63:0] target, input int expected);
        if (!can_start) $fatal(1,"cold engine busy");
        residual=target;
        launch=1;
        @(negedge clk);
        launch=0;
        while (!request && !fault) @(negedge clk);
        if (fault || rx!==expected[15:0] || result_slot!==15 || selected!==memory[expected])
            $fatal(1,"target %h expected %d got %d mass %h",target,expected,rx,selected);
    endtask
    task automatic update(input int index, input logic [63:0] amount);
        leaf={7'd127,index[11:0]};
        delta=amount;
        memory[4095+index]=memory[4095+index]+amount;
        patch=1;
        @(negedge clk);
        patch=0;
        repeat(II2 ? 1 : BURST ? 2 : 5) @(negedge clk);
    endtask
    initial begin
        #40000000;
        $fatal(1,"pair timeout");
    end
    initial begin
        repeat(4) @(negedge clk);
        rst=0;
        // Page starts one word before a BRAM bank boundary. Its last group
        // has only two entries and the unused partner sum remains X.
        for (int i=0;i<130;i++) memory[4095+i]=0;
        memory[4094]='1;
        memory[4095]=2;
        memory[4096]=3;
        memory[4097]=4;
        memory[4158]=6;
        memory[4160]=64'h8000000000000000;
        memory[4224]=7;
        load=1;
        addr=30;
        value=(127<<16)+4095;
        @(negedge clk);
        addr=31;
        value=127<<6;
        data=15;
        @(negedge clk);
        value++;
        data=64'h8000000000000000;
        @(negedge clk);
        value++;
        data=7;
        @(negedge clk);
        load=0;
        check(0,4095);
        check(1,4095);
        check(2,4096);
        check(4,4096);
        check(5,4097);
        check(9,4158);
        check(14,4158);
        check(15,4160);
        check(64'h800000000000000e,4160);
        check(64'h800000000000000f,4224);
        check(64'h8000000000000015,4224);
        // Both group parity banks must see the signed changes.
        if (BURST) begin
            update(1,64'd2);
            update(1,-64'd2);
            if (II2) begin
                @(negedge clk);
                update(1,64'd1);
                update(1,-64'd1);
            end
        end
        update(1,-64'd3);
        update(65,64'd1);
        repeat(4) @(negedge clk);
        check(2,4097);
        check(12,4160);
        check(64'h800000000000000c,4160);
        check(64'h800000000000000d,4224);
        // Every group and leaf lane, with the page starting on each
        // alignment. Poison preceding words so a missed mask is visible.
        for (int offset=0;offset<(BURST ? 8 : 4);offset++) begin
            int base;
            logic [63:0] sum;
            base=4092+offset;
            for (int i=1;i<=(BURST ? 7 : 3);i++) memory[base-i]='1;
            load=1;
            addr=30;
            value=(127<<16)+base;
            @(negedge clk);
            addr=31;
            for (int g=0;g<64;g++) begin
                value=(127<<6)+g;
                data=0;
                for (int k=0;k<64;k++) begin
                    memory[base+64*g+k]=2+(17*g+11*k)%23;
                    data+=memory[base+64*g+k];
                end
                @(negedge clk);
            end
            load=0;
            sum=0;
            for (int i=0;i<4096;i++) begin
                check(sum,base+i);
                sum+=memory[base+i];
                check(sum-1,base+i);
            end
        end
        if (GUARD) begin
            // A block can end inside a group, at any leaf alignment.
            // Poison the group totals so this must take the bypass.
            for (int n=1;n<=64;n++) begin
                load=1;
                addr=30;
                value=(1<<23)+(127<<16)+4095;
                @(negedge clk);
                addr=31;
                value=127<<6;
                data=0;
                @(negedge clk);
                load=0;
                for (int i=0;i<n;i++) memory[4095+i]=1;
                check(0,4095);
                check(n-1,4094+n);
            end
        end
        $display("PASS paired selector boundaries and %0d aligned and unaligned endpoints", BURST ? 65536 : 32768);
        $finish;
    end
endmodule
