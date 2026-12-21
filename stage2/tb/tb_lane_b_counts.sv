`timescale 1ns/1ps
module tb_lane_b_counts;
`ifdef W7_FIVE
    localparam bit PIPE_RAM = 1;
`else
    localparam bit PIPE_RAM = 0;
`endif
    localparam int LAT = PIPE_RAM ? 7 : 5;
    bit clk, reset, rd_valid, wr_valid;
    logic [5:0] rd_slot, wr_slot;
    logic [2:0] rd_len, wr_len;
    logic [35:0] rd_addr, wr_addr;
    logic [95:0] wr_data;
    logic [3:0] wr_mask;
    wire rd_ready, wr_ready, out_valid;
    wire [5:0] out_slot;
    wire [95:0] counts;
    lane_b_counts #(.PIPE_RAM(PIPE_RAM)) dut(.*);
    always #2.5 clk=~clk;
    logic [23:0] reference [32768];
    logic [95:0] expected [LAT];
    logic [5:0] slot [LAT];
    int length [LAT];
    int seen, blocked;
    int rfree[4], wfree[4], cycle;

    task automatic tick;
        #1;
        if (rd_ready !== (rfree[rd_slot%4] <= cycle) ||
            wr_ready !== (wfree[wr_slot%4] <= cycle)) $fatal(1,"wrong port availability");
        for (int j=LAT-1; j>0; j--) begin
            length[j]=length[j-1];
            expected[j]=expected[j-1];
            slot[j]=slot[j-1];
        end
        length[0]=0;
        if (rd_valid && rd_ready) begin
            slot[0]=rd_slot;
            length[0]=rd_len;
            rfree[rd_slot%4]=cycle+rd_len;
            for (int i=0; i<rd_len; i++)
                expected[0][24*i +: 24]=reference[512*rd_slot+rd_addr[9*i +: 9]];
        end else if (rd_valid) blocked++;
        if (wr_valid && wr_ready) begin
            wfree[wr_slot%4]=cycle+wr_len;
            for (int i=0; i<wr_len; i++)
                if (wr_mask[i]) reference[512*wr_slot+wr_addr[9*i +: 9]]=wr_data[24*i +: 24];
        end
        cycle++;
        @(negedge clk);
        if (out_valid !== (length[LAT-1]!=0)) $fatal(1,"read latency at %d",cycle);
        if (out_valid) begin
            if (out_slot !== slot[LAT-1]) $fatal(1,"wrong slot");
            for (int i=0; i<length[LAT-1]; i++)
                if (counts[24*i +: 24] !== expected[LAT-1][24*i +: 24])
                    $fatal(1,"cycle=%d slot=%d item=%d expected=%h got=%h",cycle,out_slot,i,expected[LAT-1],counts);
            seen++;
        end
    endtask

    initial begin
        reset=1;
        rd_slot=0; wr_slot=0;
        repeat(3) @(negedge clk);
        reset=0;
        // Populate every address. Then sustain simultaneous four-word bursts
        // in both directions, and finally check the updated store.
        for (int pass=0; pass<3; pass++) begin
            rd_valid=pass!=0;
            wr_valid=pass!=2;
            for (int base=0; base<512; base+=4) begin
                for (int k=0; k<64; k++) begin
                    rd_slot=k; wr_slot=k^32;
                    rd_len=4; wr_len=4;
                    wr_mask=pass==0 ? 15 : 4'(k+base);
                    for (int i=0; i<4; i++) begin
                        rd_addr[9*i +: 9]=base+i;
                        wr_addr[9*i +: 9]=base+i;
                        wr_data[24*i +: 24]=(pass<<23) | (k<<9) | (base+i);
                    end
                    tick();
                end
            end
        end
        if (blocked) $fatal(1,"unexpected bank stalls");
        // Revisit one bank before the last burst completes. Distinct
        // read/write slots and variable lengths exercise independent ports.
        wr_valid=1;
        for (int i=0; i<1024; i++) begin
            rd_slot=4*(i%8);
            wr_slot=rd_slot+32;
            rd_len=1+(i%4);
            wr_len=4-(i%4);
            wr_data={4{24'(i)}};
            wr_mask=15;
            tick();
        end
        rd_valid=0; wr_valid=0;
        repeat(LAT) tick();
        if (!blocked || seen+blocked!=17408) $fatal(1,"coverage");
        $display("PASS lane_b_counts latency=%0d reads=%0d blocked=%0d",LAT,seen,blocked);
        $finish;
    end
endmodule
