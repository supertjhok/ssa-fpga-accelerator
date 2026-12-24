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
`ifdef DDR_HP
    localparam bit HP=1;
`else
    localparam bit HP=0;
`endif
    wire [31:0] hp_araddr;
    wire [7:0] hp_arlen;
    wire hp_arvalid,hp_rready;
    bit hp_arready,hp_rlast,hp_rvalid;
    logic [63:0] hp_rdata;
    bit [1:0] hp_rresp;
`ifdef DDR_MIG
    localparam bit MIG=1;
`else
    localparam bit MIG=0;
`endif
`ifdef DDR_PIPE
    localparam bit PIPE=1;
`else
    localparam bit PIPE=0;
`endif
`ifdef DDR_FLOW
    localparam bit FLOW=1;
`else
    localparam bit FLOW=0;
`endif
`ifdef DDR_WINDOW
    localparam bit WINDOW=1;
`else
    localparam bit WINDOW=0;
`endif
`ifdef DDR_RAPID
    localparam bit RAPID=1;
`else
    localparam bit RAPID=0;
`endif
`ifdef DDR_RESTORE
    localparam bit RESTORE=1;
`else
    localparam bit RESTORE=0;
`endif
`ifdef DDR_OFFSET
    localparam bit OFFSET=1;
`else
    localparam bit OFFSET=0;
`endif
`ifdef DDR_THIN
    localparam bit THIN=1;
`else
    localparam bit THIN=0;
`endif
`ifdef DDR_PARALLEL
    localparam bit PARALLEL=1;
`else
    localparam bit PARALLEL=0;
`endif
`ifdef DDR_OVERLAP
    localparam bit OVERLAP=1;
`else
    localparam bit OVERLAP=0;
`endif
`ifdef DDR_SPARSE
    localparam bit SPARSE=1;
`else
    localparam bit SPARSE=0;
`endif
`ifdef DDR_EXT
    localparam bit EXT=1;
`else
    localparam bit EXT=0;
`endif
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
`ifdef DDR_PAIR
    localparam bit PAIR=1;
`else
    localparam bit PAIR=0;
`endif
`ifdef DDR_PREFETCH
    localparam bit PREFETCH=1;
`else
    localparam bit PREFETCH=0;
`endif
`ifdef DDR_WIDE
    localparam bit WIDE=1;
`else
    localparam bit WIDE=0;
`endif
    localparam int LAST = WIDE ? 30719 : PIPE ? 20479 : 16383;
    wire dram_req,dram_wr,dram_ack,dram_bad,dram_ready,recal;
    wire [15:0] dram_line;
    wire hold_reads;
    wire [255:0] dram_payload,dram_result;
    wire [31:0] thermal;
    lane_b_ddr #(.AUTO(AUTO!=0),.HP(HP),.MIG(MIG),.PIPE(PIPE),.FLOW(FLOW),.WIDE(WIDE),.PREFETCH(PREFETCH),.PAIR(PAIR),.QUAD(QUAD),.BURST(BURST),.II2(II2),.WINDOW(WINDOW),.COMPACT(COMPACT),.GUARD(GUARD),.EXT(EXT),.SPARSE(SPARSE),.OVERLAP(OVERLAP),.PARALLEL(PARALLEL),.THIN(THIN),.OFFSET(OFFSET),.RESTORE(RESTORE),.RAPID(RAPID)) dut (.*);
    always #2.5 clk = !clk;
    integer f, op, addr, line_no=0, cold=0, refreshes=0;
    logic [31:0] payload [6];
    logic [127:0] payload_meta;
    logic [31:0] status, masks, field;
`ifdef DDR_ACTIVITY
    logic [63:0] commands [753664];
`else
    logic [63:0] commands [4096];
`endif
    int ncommands=0;
    bit collect=HP;
    int inject=0,flip=0,rejected=0;
    logic [255:0] edges=0,prior_edges=0;
    logic [255:0] long_edges [32];
    int high_water=0;
    bit mixed_seen,full_meta;
    always @(posedge clk) if (PREFETCH && !rst) begin
        if (dut.peak_meta>=4) full_meta <= 1;
        if (dut.mixed_reads) mixed_seen <= 1;
        if (dut.outstanding>(BURST ? 7 : 4)) $fatal(1,"DDR credit overflow");
    end
    logic [511:0] memory [64512];
    bit ui_clk;
    always #2.7 ui_clk = !ui_clk;
    if (MIG) begin : sodimm
        wire [27:0] app_addr;
        wire [2:0] app_cmd;
        wire [511:0] app_wdf_data;
        wire app_en,app_wdf_wren;
        bit app_rdy,app_wdf_rdy,app_rd_data_valid;
        logic [511:0] app_rd_data,pending;
        integer cycle=0;
        ssa_mig_bridge #(.PIPE(PIPE)) bridge (.clk,.rst,.ui_clk,.ui_rst(rst),.calibrated(!rst),.temperature(12'd2600),
            .recal_count(8'd3),.hold_reads,.req(dram_req),.wr(dram_wr),.line(dram_line),.payload(dram_payload),
            .result(dram_result),.ack(dram_ack),.bad(dram_bad),.ready(dram_ready),.thermal,
            .app_addr,.app_cmd,.app_en,.app_rdy,.app_wdf_data,.app_wdf_wren,.app_wdf_rdy,
            .app_rd_data,.app_rd_data_valid,.app_rd_data_end(1'b1));
        // Long variable issue stalls, with enough return latency for
        // multiple cold descriptors to remain in flight simultaneously.
        localparam int LAT = PIPE ? 12 : 1;
        integer burst_pairs=0;
        bit previous_read;
        always @(posedge ui_clk) begin
            previous_read <= app_rd_data_valid;
            if (app_rd_data_valid && previous_read) burst_pairs++;
        end
        bit [LAT-1:0] returning;
        logic [511:0] responses [LAT];
        always @(posedge clk) if (PIPE && !rst && dut.outstanding>high_water)
            high_water <= dut.outstanding;
        always @(posedge ui_clk) begin
            cycle <= cycle+1;
            // Model refresh stalls and consecutive returns from queued
            // descriptors, including slots that share a counts bank.
`ifdef DDR_ACTIVITY
            app_rdy <= cycle%8!=0;
`else
            app_rdy <= PIPE ? cycle%1024<16 : cycle%4==1;
`endif
            app_wdf_rdy <= cycle%3==2;
            app_rd_data_valid <= returning[LAT-1];
            app_rd_data <= responses[cycle%LAT];
            returning <= returning<<1;
            if (app_wdf_wren && app_wdf_rdy) pending <= app_wdf_data;
            if (app_en && app_rdy) begin
                if (app_cmd==0) memory[app_addr>>3] <= pending;
                else begin
                    returning[0] <= 1;
                    responses[cycle%LAT] <= memory[app_addr>>3];
                    if ((app_addr>>3)<=LAST) begin
`ifndef DDR_ACTIVITY
                        if (app_addr>>3 != LAST) $fatal(1,"wrong PL descriptor address");
`endif
                        cold++;
                    end
                end
            end
        end
    end
`ifndef DDR_ACTIVITY
    if (FLOW) begin : check_overlap
        // A later round must actually overlap its predecessor. Every
        // published draw belongs to a clean slot with no pending replay.
        int cycle, prior, pairs;
        always @(posedge clk) begin
            cycle <= cycle+1;
            if (rst || dut.init) prior <= -1000;
            else if (dut.retire) begin
                if (dut.dirty[dut.retiring] || dut.missed[dut.retiring])
                    $fatal(1,"retiring a blocked slot");
                if (dut.retiring==0) begin
                    if (cycle-prior<dut.PERIOD) $fatal(1,"premature slot reuse");
                    if (cycle-prior==dut.PERIOD) pairs <= pairs+1;
                    prior <= cycle;
                end
            end
        end
        final if (!pairs) $fatal(1,"no overlapping slot rounds");
    end
    if (WIDE) begin : check_search
        bit early, across, tandem, external_record;
        always @(posedge clk) if (!rst && !dut.init) begin
            if (dut.direct_ddr.queue.credits > (BURST ? 7 : 4)) $fatal(1,"exhausted cold search credits");
            if (dut.hp_replay && dut.hold_reads) $fatal(1,"replay before hot burst cleared");
            if (dut.meta_req && (dut.edge_req || dut.direct_ddr.request))
                $fatal(1,"concurrent memory owners");
            if (dut.early_searches) early <= 1;
            if (dut.across_rounds) across <= 1;
            if (dut.direct_ddr.reserve && dut.direct_ddr.cold.tandem.active) tandem <= 1;
            if (dut.meta_req) external_record <= 1;
        end
        final if (!early || !across || !tandem || !external_record)
            $fatal(1,"missing v18 coverage early=%b across=%b tandem=%b external=%b",
                   early,across,tandem,external_record);
    end
    if (PREFETCH) begin : check_tokens
        wire [17:0] pos = dut.automatic_service.repair.pos;
        wire [17:0] scan = dut.automatic_service.repair.stream.scan;
        logic [15:0] index;
        int peak_tokens;
        wire [5:0] queued = (dut.automatic_service.repair.stream.tail -
                             dut.automatic_service.repair.stream.head) & (WINDOW ? 63 : 15);
        always @(posedge clk) if (!rst && !dut.init && !flip) begin
            if (queued > peak_tokens) peak_tokens <= queued;
            if (queued > (WINDOW ? 32 : 8)) $fatal(1,"token overflow");
            if (dut.automatic_service.repair.stream.scanning &&
                    (scan<pos || scan-pos!=queued)) $fatal(1,"invalid CSR lookahead");
            if (dut.automatic_service.repair.issue) begin
                index = long_edges[pos[8:4]][pos[3:0]*16 +: 16];
                if (index>=24576 && (!COMPACT || !dut.automatic_service.repair.use_inline) && dut.automatic_service.repair.spill_data !==
                        memory[33792+(index>>1)][128*index[0] +: 107])
                    $fatal(1,"wrong repair metadata for reaction %d",index);
            end
        end
        if (COMPACT) begin : inline_check
            bit [7:0] valid;
            logic [106:0] expected_meta [8];
            int inline_count;
            always @(posedge clk) begin
                valid <= {valid[6:0], !rst && !dut.init && !flip &&
                          dut.automatic_service.repair.issue && dut.automatic_service.repair.use_inline};
                if (dut.automatic_service.repair.issue && !flip) begin
                    automatic logic [15:0] i = dut.automatic_service.repair.issue_id;
                    expected_meta[0] <= memory[33792+(i>>1)][128*i[0] +: 107];
                end
                for (int k=1;k<8;k++) expected_meta[k] <= expected_meta[k-1];
                if (valid[7]) begin
                    inline_count++;
                    if (dut.automatic_service.repair.record[106:0] !== expected_meta[7])
                        $fatal(1,"compact metadata mismatch: %h expected %h",
                            dut.automatic_service.repair.record[106:0],expected_meta[7]);
                end
            end
            final if (inline_count==0) $fatal(1,"no compact record");
        end
        final begin
            $display("Peak repair tokens %0d",peak_tokens);
            if (II2 && peak_tokens!=(WINDOW ? 32 : 8)) $fatal(1,"window never filled");
        end
    end
    if (PIPE) begin : check_retirement
        bit [2:0] recent;
        always @(posedge clk) begin
            if (dram_ack && !dut.loading && |recent)
                $fatal(1,"back-to-back retirement violates population bank reuse");
            recent <= {recent[1:0],dram_ack && !dut.loading};
        end
        final if (!sodimm.burst_pairs) $fatal(1,"no consecutive MIG read replies");
    end
`endif
    task automatic put_line(input logic [15:0] a,input logic [255:0] v);
        memory[a]={~{v[248:0],v[255:249]} ^ {240'd0,a},v};
    endtask
    // Hold AR and R independently, including gaps between descriptor halves.
    initial if (HP) forever begin
        @(negedge clk);
        if (hp_arvalid) begin
            repeat (3) @(negedge clk);
            hp_arready=1;
            @(negedge clk);
            hp_arready=0;
            if (hp_arlen==15) begin
                if (hp_araddr[6:0] || hp_araddr>=8*ncommands) $fatal(1,"setup address");
            end else if (MIG) begin
                if (hp_arlen!==3 || hp_araddr!==0) $fatal(1,"bad MIG source");
            end else begin
                if (hp_arlen!==1 || hp_araddr!==32'h17fff0) $fatal(1,"descriptor address %x",hp_araddr);
                cold++;
            end
            for (int b=0;b<=hp_arlen;b++) begin
                if (b%3==1) repeat (2) @(negedge clk);
                hp_rlast=b==hp_arlen || (inject==2 && b==6);
                hp_rresp=inject==1 && b==5 ? 2'b10 : 0;
                hp_rdata=(MIG || hp_arlen==15) ? commands[hp_araddr/8+b] : {payload[2*b+1],payload[2*b]};
                hp_rvalid=1;
                do @(posedge clk); while (!hp_rready);
                @(negedge clk);
                hp_rvalid=0;
                if (hp_rlast) break;
            end
        end
    end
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
    if (RAPID) begin : check_forward
        int cycle, last[16], pairs, skipped, reads;
        always @(posedge clk) begin
            cycle <= cycle+1;
            if (rst || dut.init) begin
                for (int i=0;i<16;i++) last[i] <= -1000;
                pairs <= 0;
                skipped <= 0;
                reads <= 0;
            end else begin
                if (dut.retire) begin
                    if (dut.done[dut.retiring] || dut.missed[dut.retiring] || dut.dirty[dut.retiring])
                        $fatal(1,"illegal retirement");
                    if (cycle-last[dut.retiring]<42) $fatal(1,"short revisit");
                    if (cycle-last[dut.retiring]==42) pairs <= pairs+1;
                    last[dut.retiring] <= cycle;
                end
                if (dut.edge_req && dut.automatic_service.repair.fetch) reads <= reads+1;
                if (dut.auto_range && dut.automatic_service.repair.same_upper) skipped <= skipped+1;
                if (dut.auto_restart && dut.outstanding) $fatal(1,"pending reads at restart");
            end
        end
        final $display("W7 block totals %d forwarded turns %d scan reads %d unchanged",pairs,reads,skipped);
    end
    integer fast_count=0;
    bit [8191:0] expected_groups;
    bit [127:0] expected_bounds;
    if (RESTORE) always @(posedge clk) begin
        if (rst || dut.init) begin
            expected_groups='0;
            expected_bounds='0;
        end else begin
            if (dut.auto_patch) expected_groups[dut.leaf[18:6]]=1;
            if (dut.auto_range) expected_bounds[dut.auto_species[11:5]]=1;
        end
    end
    int expected_updates[128], expected_patches[128];
    if (OVERLAP) begin : check_overlap
        integer fence;
        always @(posedge clk) begin
            if (rst || dut.init) begin
                fence = 0;
                for (int b=0;b<128;b++) begin
                    expected_updates[b]=0;
                    expected_patches[b]=0;
                end
            end else begin
                if (fence>0) begin
                    if (dut.automatic_service.repair.set_range ||
                        dut.automatic_service.repair.restart || dut.automatic_service.repair.issue)
                        $fatal(1,"repair drain fence violated");
                    fence--;
                end
                if (dut.automatic_service.repair.issue &&
                    dut.automatic_service.repair.pos+1 == dut.automatic_service.repair.limit)
                    fence=49;
                if (dut.automatic_service.repair.ready)
                    expected_updates[dut.automatic_service.repair.index[18:12]]++;
                if (dut.automatic_service.repair.patch)
                    expected_patches[dut.automatic_service.repair.leaf[18:12]]++;
            end
        end
    end
    task automatic check_profile;
        logic [31:0] prof[8], issued, waiting, elapsed;
        for (int j=0;j<8;j++) rd(148+j,prof[j]);
        rd(7,issued);
        rd(13,elapsed);
        rd(147,waiting);
        if (prof[0] !== issued+prof[1]+prof[2]+prof[3]+waiting ||
            prof[1] !== (PARALLEL ? 0 : issued) || prof[0]+prof[4]>elapsed || prof[7]>issued)
            $fatal(1,"bad II2 launch, gap, wait or drain accounting");
        fast_count += prof[7];
        if (RESTORE) begin
            logic [31:0] word;
            for (int i=0;i<256;i++) begin
                rd(1024+i,word);
                if (word!==expected_groups[32*i +: 32]) $fatal(1,"bad selector mask %d",i);
            end
            for (int i=0;i<4;i++) begin
                rd(768+i,word);
                if (word!==expected_bounds[32*i +: 32]) $fatal(1,"bad range mask %d",i);
            end
            $display("W7 block totals %d dirty groups %d bound regions",
                     $countones(expected_groups),$countones(expected_bounds));
        end
        if (OVERLAP) begin
            int updates, patches, sum_u, sum_p;
            if (PARALLEL) begin
                logic [31:0] zeros, changed, adjacent;
                rd(156,zeros);
                rd(157,changed);
                rd(158,adjacent);
                if (zeros>issued || changed>zeros || adjacent+prof[7]>issued)
                    $fatal(1,"invalid parallel repair counters");
                $display("W7 block totals %d bypassed %d to zero %d adjacent",zeros,changed,adjacent);
            end
            sum_u=0;
            sum_p=0;
            for (int b=0;b<128;b++) begin
                rd(512+b,updates);
                rd(640+b,patches);
                if (updates!==expected_updates[b] || patches!==expected_patches[b])
                    $fatal(1,"bad block %d updates %d patches %d",b,updates,patches);
                sum_u+=updates;
                sum_p+=patches;
            end
            rd(12,patches);
            if (sum_u!==issued || sum_p!==patches) $fatal(1,"bad repair totals");
            $display("W7 block totals %d updates %d patches %d repair cycles",sum_u,sum_p,elapsed);
        end
    endtask
    task automatic wait_idle;
        do rd(1,status); while (status[0]);
        if (status[2]) $fatal(1,"fault at line %d",line_no);
    endtask
`ifdef DDR_ACTIVITY
    // The SAIF window spans a complete staged run. Keep setup traffic,
    // end-state validation and the testbench itself outside the trace.
    initial begin : activity
        logic [255:0] raw;
        logic [63:0] total;
        f=$fopen("activity.txt","r");
        if ($fscanf(f,"%d %h",ncommands,total)!=2 || ncommands<16 || ncommands>753664)
            $fatal(1,"missing setup");
        for (int i=0;i<ncommands;i++)
            if ($fscanf(f,"%h",commands[i])!=1) $fatal(1,"bad HP0 stream");
        for (int i=0;i<64512;i++) begin
            if ($fscanf(f,"%h",raw)!=1) $fatal(1,"bad DDR contents");
            put_line(i,raw);
        end
        repeat(5) @(negedge clk);
        rst=0;
        wr(128,'h100000);
        wr(129,0);
        wr(130,ncommands/16);
        wait_idle();
        wr(16,total[31:0]);
        wr(17,total[63:32]);
        $display("START W7 ACTIVITY %t",$time);
        $stop;
        wr(10,0);
        wait_idle();
        $display("END W7 ACTIVITY %t",$time);
        $stop;
        check_profile();
        while ($fscanf(f,"%d %h %h",op,addr,expected)==3) begin
            if (op==0) wr(addr,expected);
            else begin
                rd(addr,field);
                if (field!==expected) $fatal(1,"activity mismatch %d: %h expected %h",addr,field,expected);
            end
        end
        $display("PASS W7 ACTIVITY peak %d",high_water);
        $finish;
    end
    initial begin
        #100000000;
        $fatal(1,"activity timeout");
    end
`else
    initial begin
        #20000000;
        $fatal(1,"timeout at line %d",line_no);
    end
    initial begin
        f=$fopen("program.txt","r");
        for (int k=0;k<32;k++) long_edges[k]=0;
        if (WIDE) for (int k=46080;k<64512;k++) memory[k]=0;
        repeat(5) @(negedge clk);
        rst=0;
        while ($fscanf(f,"%d %h %h",op,addr,expected)==3) begin
            line_no++;
            if (op==5) flip=addr;
            else if (op==0 && MIG && addr==23) begin
                if (PREFETCH) begin
                    if (expected[15:9]!=7'h5f) $fatal(1,"unexpected CSR range");
                    long_edges[expected[8:4]][expected[3:0]*16 +: 16]=expected[31:16];
                end else if (PIPE) begin
                    if (expected[4]) edges[expected[3:0]*16 +: 16]=expected[31:16];
                    else prior_edges[expected[3:0]*16 +: 16]=expected[31:16];
                end else if (expected[16:4]!=8191) $fatal(1,"expected final CSR line");
                else edges[expected[3:0]*16 +: 16]={1'b0,expected[31:17]};
            end else if (op==0 && collect && addr!=13) begin
                if (WIDE && addr==24 && expected>=24576) begin
                    // Same two immutable 128-bit repair records per line as firmware.
                    payload_meta={commands[ncommands-3][31:0],commands[ncommands-4][31:0],
                                  commands[ncommands-5][31:0],commands[ncommands-6][31:0]};
                    put_line(33792+(expected>>1),expected[0] ?
                        {payload_meta,memory[33792+(expected>>1)][127:0]} : {128'd0,payload_meta});
                end
                commands[ncommands++]={addr,expected};
            end
            else if (op==4) begin
                while (ncommands%16) commands[ncommands++]=0;
                wr(128,'h100000);
                wr(129,0);
                wr(130,ncommands/16);
                wait_idle();
                if (MIG) begin
                    wr(131,0);
                    wr(132,1);
                    wait_idle();
                    if (memory[0][255:0]!=={commands[3],commands[2],commands[1],commands[0]})
                        $fatal(1,"PL DDR write");
                    if (!dram_ready || thermal!=={8'd3,12'd2600,12'd2600}) $fatal(1,"XADC");
                    if (PAIR) put_line(LAST,{2{payload[3],payload[2],payload[1],payload[0]}});
                    else put_line(LAST,{payload[3],payload[2],payload[1],payload[0],128'd0});
                    put_line(WIDE ? 46079 : PIPE ? 30719 : 24575,edges);
                    if (PIPE) put_line(WIDE ? 46078 : 30718,prior_edges);
                    if (PREFETCH) for (int k=0;k<32;k++) put_line(46048+k,long_edges[k]);
                    if (flip) memory[flip][25]=!memory[flip][25];
                end
                ncommands=0;
                collect=0;
            end else if (op==0) wr(addr,expected);
            else if (op==3) payload[addr]=expected;
            else begin
                if (flip && op==2) begin
                    do rd(1,status); while (status[0]);
                    if (!status[2]) $fatal(1,"undetected DQ25 corruption on line %d",flip);
                    if (GUARD) begin
                        rd(160,field);
                        if ({field[31],field[11:0]}!==13'h1001) $fatal(1,"wrong first cause %h",field);
                        rd(161,field);
                        if (field[15:0]!==flip[15:0]) $fatal(1,"wrong failing line %h vs %d",field,flip);
                    end
                    rejected++;
                    collect=1;
                    continue;
                end
                if (flip) continue;
                if (op==2) begin
                    wait_idle();
                    if (II2) check_profile();
                    if (HP) begin
                        if (status[3]) $fatal(1,"HP requested PS replay");
                        collect=1;
                    end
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
        if (HP) begin
            ncommands=16;
            for (int i=0;i<16;i++) commands[i]=0;
            for (inject=1;inject<=2;inject++) begin
                wr(130,1);
                do rd(1,status); while (status[0]);
                if (!status[2]) $fatal(1,"failed to reject HP read error %d",inject);
                if (GUARD) begin
                    rd(160,field);
                    if ({field[31],field[11:0]}!==13'h1002) $fatal(1,"wrong HP cause %h",field);
                end
            end
        end
        if (WINDOW && high_water!=7) $fatal(1,"missing seven-read coverage");
        if (II2 && !(fast_count>0)) $fatal(1,"no two-cycle repair issues");
        if (PIPE && (BURST ? (high_water<4 || high_water>7) : (high_water!=4))) $fatal(1,"outstanding %d",high_water);
        if (PREFETCH && (!mixed_seen || !full_meta))
            $fatal(1,"missing prefetch coverage mixed=%b full=%b",mixed_seen,full_meta);
        if (MIG && rejected!=(COMPACT ? 3 : PREFETCH ? 4 : WIDE ? 3 : 2)) $fatal(1,"incomplete corruption checks");
        if (AUTO && !HP && !refreshes) $fatal(1,"no cold refreshes");
        if (!cold) $fatal(1,"no cold cases");
        $display("PASS DDR proposal transactions %d cold replays %d refreshes %d rejected %d peak %d",line_no,cold,refreshes,rejected,high_water);
        $finish;
    end
`endif
endmodule
