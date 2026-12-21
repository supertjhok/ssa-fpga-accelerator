`timescale 1ns/1ps
module tb_lane_b_select;
    localparam int D=12;
    bit clk, reset, valid, wr_valid, patch;
    logic [1:0] op;
    logic [D-1:0] wr_node, expected;
    logic [63:0] wr_left, target;
    wire ready, wr_ready, out_valid;
    wire [D-1:0] reaction;
    lane_b_select #(.DEPTH(D)) dut(.patch(patch), .leaf(wr_node), .delta(wr_left), .remainder(), .*);
    always #2.5 clk=~clk;
    logic [D:0] checks [2*D];
    int fd, n, sent, seen, writes, holds, patches;
    task automatic tick;
        if (valid && ready) sent++;
        for (int i=2*D-1; i>0; i--) checks[i] = checks[i-1];
        checks[0] = {valid && ready, expected};
        @(negedge clk);
        if (out_valid !== checks[2*D-1][D]) $fatal(1,"incorrect pipeline latency");
        if (out_valid) begin
            if (reaction !== checks[2*D-1][D-1:0])
                $fatal(1,"vector %d got %h expected %h",seen,reaction,checks[2*D-1][D-1:0]);
            seen++;
        end
    endtask
    initial begin
        reset=1;
        repeat(3) @(negedge clk);
        for (int i=0; i<2*D; i++) checks[i]='0;
        reset=0;
        fd=$fopen("tree_vectors.txt","r");
        if (!fd) $fatal(1,"no input");
        while (!$feof(fd)) begin
            n=$fscanf(fd,"%h %h %h\n",op,wr_node,wr_left);
            if (n!=3) $fatal(1,"bad input");
            valid=op==0;
            wr_valid=op==1;
            target=wr_left;
            expected=wr_node;
            #1;
            if (op==2) begin
                while (!wr_ready) tick();
                patch=1;
                tick();
                patch=0;
                patches++;
                repeat (4) tick();
            end else if (wr_valid) begin
                while (!wr_ready) begin
                    if (ready || holds>1000) $fatal(1,"bad write handshake");
                    holds++;
                    tick();
                end
                if (seen!=sent) $fatal(1,"tree write before drain");
                writes++;
            end else if (!ready) $fatal(1,"unexpected stall");
            tick();
        end
        valid=0;
        repeat(2*D) tick();
        if (sent!=seen || !holds) $fatal(1,"missing responses or no drain");
        $display("PASS lane_b_select checked %0d targets and %0d writes and %0d patches",seen,writes,patches);
        $finish;
    end
endmodule
