`timescale 1ns/1ps
module tb_lane_b_rate;
    localparam int LATENCY=25;
    bit clk, reset, valid;
    logic [95:0] counts;
    logic [7:0] offsets;
    logic [23:0] mantissa;
    logic signed [7:0] rate_shift;
    wire out_valid, range_error;
    wire [63:0] rate;
    lane_b_rate dut(.*);
    always #2.5 clk = ~clk;

    logic [63:0] expected;
    logic fail;
    logic [65:0] queue [LATENCY];
    int fd, n, seen, sent;
    initial begin
        fd = $fopen("rate_vectors.txt","r");
        if (!fd) $fatal(1,"no input");
        reset=1;
        repeat(3) @(negedge clk);
        reset=0;
        for (int i=0; i<LATENCY; i++) queue[i]='0;
        while (!$feof(fd) || seen < sent) begin
            n = $fscanf(fd,"%h %h %h %h %h %h %h\n",valid,counts,offsets,mantissa,rate_shift,expected,fail);
            if (n!=7 && !$feof(fd)) $fatal(1,"invalid vector");
            if (n!=7) valid=0;
            if (valid) sent++;
            for (int i=LATENCY-1; i>0; i--) queue[i]=queue[i-1];
            queue[0]={valid,fail,expected};
            @(negedge clk);
            if (out_valid !== queue[LATENCY-1][65]) $fatal(1,"latency mismatch at %d",sent);
            if (out_valid) begin
                if (range_error !== queue[LATENCY-1][64] ||
                    (!range_error && rate !== queue[LATENCY-1][63:0]))
                    $fatal(1,"vector %d: got %h/%b expected %h",seen,rate,range_error,queue[LATENCY-1]);
                seen++;
            end
        end
        $display("PASS lane_b_rate checked %0d valid vectors", seen);
        $finish;
    end
endmodule
