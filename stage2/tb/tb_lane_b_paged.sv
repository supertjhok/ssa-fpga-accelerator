`timescale 1ns/1ps
module tb_lane_b_paged;
    bit clk, rst=1, bus_we, bus_re;
    logic [11:0] bus_addr;
    logic [31:0] bus_wdata;
    wire [31:0] bus_rdata;
    wire bus_rvalid;
    lane_b_paged dut(.*);
    always #2.5 clk=!clk;
    logic [63:0] root[256], hot[8192];
    int checks;
    initial begin
        #2000000;
        $fatal(1,"timeout");
    end

    task automatic wr(input int a,input logic [31:0] v);
        bus_we=1; bus_addr=a; bus_wdata=v;
        @(negedge clk); bus_we=0;
        repeat (2) @(negedge clk);
    endtask
    task automatic load(input int a,input int index,input logic [63:0] v);
        wr(2,v[31:0]); wr(3,v[63:32]); wr(a,index);
    endtask
    task automatic check(input int a,input logic [31:0] expected);
        bus_re=1; bus_addr=a;
        @(negedge clk); bus_re=0;
        while (!bus_rvalid) @(negedge clk);
        if (bus_rdata !== expected)
            $fatal(1,"case %d, register %d, got %h expected %h",checks,a,bus_rdata,expected);
        @(negedge clk);
    endtask
    task automatic select_one(input logic [63:0] t);
        logic [63:0] r;
        int i,j,b;
        wr(2,t[31:0]); wr(7,t[63:32]);
        r=t;
        i=1;
        while (i<128) begin
            i=2*i;
            if (r>=root[i]) begin r=r-root[i]; i++; end
        end
        b=i-128;
        if (b==63) begin
            j=1;
            while (j<4096) begin
                j=2*j;
                if (r>=hot[j]) begin r=r-hot[j]; j++; end
            end
            check(8,(1<<19)|(b<<12)|(j-4096));
        end else begin
            check(8,b<<12);
            check(9,r[31:0]); check(10,r[63:32]);
        end
        checks++;
    endtask

    initial begin
        repeat(5) @(negedge clk);
        rst=0;
        check(0,32'h55b70101);
        wr(1,128+63);
        for (int j=0;j<8192;j++) hot[j]=0;
        for (int j=0;j<256;j++) root[j]=0;
        hot[4096]=1; hot[6145]=64'h100000005; hot[8191]=7;
        for (int j=4095;j>0;j--) begin
            hot[j]=hot[j*2]+hot[j*2+1];
            load(5,j,hot[j*2]);
        end
        root[128]=64'h800000008; root[191]=hot[1]; root[255]=50;
        for (int j=127;j>0;j--) begin
            root[j]=root[j*2]+root[j*2+1];
            load(4,j,root[j*2]);
        end
        for (int trial=0;trial<3;trial++) begin
            select_one(0); select_one(root[128]-1);
            select_one(root[128]); select_one(root[128]+1);
            select_one(root[128]+root[191]-1); select_one(root[128]+root[191]);
            select_one(root[1]-1);
            for (int a=0;a<100;a++) select_one({$urandom,$urandom}%root[1]);
            if (!trial) begin
                load(6,63<<12,-64'd1);
                for (int j=4096;j>0;j=j/2) hot[j]=hot[j]-1;
                for (int j=191;j>0;j=j/2) root[j]=root[j]-1;
            end else if (trial==1) begin
                load(6,0,64'h100000000);
                for (int j=128;j>0;j=j/2) root[j]=root[j]+64'h100000000;
            end
        end
        $display("PASS paged selector %d",checks);
        $finish;
    end
endmodule
