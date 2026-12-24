// v14. A single in-flight HP0 INCR read, either a 128-byte stream of
// setup writes or one 16-byte descriptor. Both are naturally aligned
// and cannot straddle a 4 KiB AXI boundary. No PS writes during ownership.
`default_nettype none
module lane_b_ddr_hp #(parameter bit MIG=0,PIPE=0,WIDE=0,OFFSET=0) (
    output wire copy,
    output logic [15:0] destination,
    output logic [255:0] buffer_data,
    input wire copied,copy_error,
    input wire clk,rst,
    input wire wr,
    input wire [11:0] addr,
    input wire [31:0] value,
    output logic [31:0] araddr,
    output wire [7:0] arlen,
    output wire arvalid,
    input wire arready,
    input wire [63:0] rdata,
    input wire [1:0] rresp,
    input wire rlast,rvalid,
    output wire rready,
    output logic cfg_we,
    output logic [5:0] cfg_addr,
    output logic [31:0] cfg_data,
    output wire loading,
    output logic error,
    input wire request,
    input wire [15:0] rx,
    output wire replay,
    output logic [127:0] descriptor,
    output logic [31:0] reads
);
    typedef enum logic [2:0] {IDLE,ADDRESS,RECEIVE,FLUSH,RETURN_RX,WRITE_LINE,WAIT_WRITE} phase_t;
    phase_t phase;
    logic [31:0] base,commands;
    logic [15:0] left;
    // Exclusive end in tagged PL lines. Widen before adding so a bad
    // range cannot wrap around into the descriptor or dependency tables.
    wire [16:0] limit_line = {1'b0,value[31:16]} + {1'b0,value[15:0]};
    wire range_ok = (limit_line <= 17'd30720) ||
                    (value[31:16] >= 16'd46080 && limit_line <= 17'd64512);
    logic [3:0] beat;
    logic setup,transfer;
    assign copy = MIG && phase==WRITE_LINE;
    assign arvalid = phase==ADDRESS;
    assign arlen = MIG && transfer ? 8'd3 : setup ? 8'd15 : 8'd1;
    // With one outstanding burst the sink can always accept a beat.
    // Register the return bus before decoding commands and checking RLAST.
    assign rready = 1'b1;
    logic beat_valid,last;
    logic [63:0] payload;
    logic [1:0] response;
    always_ff @(posedge clk) begin
        beat_valid <= rvalid && !rst;
        last <= rlast;
        payload <= rdata;
        response <= rresp;
    end
    assign replay = phase==RETURN_RX && !error;
    assign loading = phase!=IDLE && setup;
    always_ff @(posedge clk) begin
        cfg_we <= 0;
        if (rst) begin
            phase <= IDLE;
            error <= 0;
            reads <= 0;
            transfer <= 0;
        end else case (phase)
            IDLE: if (request) begin
                araddr <= base+{12'd0,rx,4'd0};
                setup <= 0;
                phase <= ADDRESS;
            end else if (wr) case (addr)
                128: base <= value;
                129: commands <= value;
                // v15 streams aligned 32-byte descriptor or CSR payloads.
                // Bit 16 selects the edge region after the descriptor table.
                131: if (MIG) commands <= value;
                132: if (MIG && !error) begin
                    if (|commands[4:0] || !value[15:0] ||
                        (WIDE ? (value[31:16]>2 || value[15:0]>(value[17] ? 18432 : value[16] ? 15360 : 30720)) :
                         value[15:0]>(value[16] ? (PIPE ? 10240 : 8192) : (PIPE ? 20480 : 16384)))) error <= 1;
                    else begin
                        destination <= WIDE ? (value[17] ? 46080 : value[16] ? 30720 : 0) : value[16] ? (PIPE ? 20480 : 16384) : 0;
                        transfer <= 1;
                        setup <= 1;
                        araddr <= commands;
                        left <= value[15:0];
                        phase <= ADDRESS;
                    end
                end
                // v38. Absolute destination and count in 32-byte payload
                // lines. Dependency edges are immutable during a rate edit.
                176: if (OFFSET && MIG && WIDE && !error) begin
                    if (|commands[4:0] || !value[15:0] || !range_ok) error <= 1;
                    else begin
                        destination <= value[31:16];
                        transfer <= 1;
                        setup <= 1;
                        araddr <= commands;
                        left <= value[15:0];
                        phase <= ADDRESS;
                    end
                end
                130: begin
                    transfer <= 0;
                    error <= |base[3:0] || |commands[6:0] || !value || |value[31:16];
                    reads <= 0;
                    left <= value[15:0];
                    setup <= 1;
                    araddr <= commands;
                    phase <= ADDRESS;
                end
                default: ;
            endcase
            ADDRESS: if (arready) begin
                beat <= 0;
                phase <= RECEIVE;
            end
            RECEIVE: if (beat_valid) begin
                beat <= beat+1'b1;
                if (|response || last!=(beat==arlen[3:0])) error <= 1;
                if (MIG && transfer) buffer_data <= {payload,buffer_data[255:64]};
                else if (setup) begin
                    cfg_we <= !error && !(|response);
                    cfg_addr <= payload[37:32];
                    cfg_data <= payload[31:0];
                end else if (beat==0) descriptor[63:0] <= payload;
                else descriptor[127:64] <= payload;
                if (last) begin
                    if (MIG && transfer) phase <= (error || |response || beat!=3) ? FLUSH : WRITE_LINE;
                    else if (!setup) begin
                        phase <= RETURN_RX;
                        reads <= reads+1;
                    end else if (left==1 || error || |response || beat!=15) phase <= FLUSH;
                    else begin
                        araddr <= araddr+128;
                        left <= left-1'b1;
                        phase <= ADDRESS;
                    end
                end
            end
            WRITE_LINE: phase <= WAIT_WRITE;
            WAIT_WRITE: if (copied) begin
                if (copy_error) error <= 1;
                if (left==1 || copy_error) phase <= FLUSH;
                else begin
                    destination <= destination+1'b1;
                    left <= left-1'b1;
                    araddr <= araddr+32;
                    phase <= ADDRESS;
                end
            end
            default: phase <= IDLE;
        endcase
    end
endmodule

// Inclusive prefixes, one quartet per clock. A partial tail may
// contain stale entries. The consumer takes the earliest underflow,
// so later prefixes cannot affect the winning index or residual.
module lane_b_ddr_prefix (
    input wire clk,
    input wire [63:0] mass [4],
    input wire [63:0] residual,
    output wire [3:0] hit,
    output wire [63:0] diff [4],
    output logic [63:0] weight [4]
);
    logic [63:0] a [4],lo,hi,prefix [4];
    always_ff @(posedge clk) begin
        lo <= mass[0]+mass[1];
        hi <= mass[2]+mass[3];
        for (int i=0;i<4;i++) begin
            a[i] <= mass[i];
            weight[i] <= a[i];
        end
        prefix[0] <= a[0];
        prefix[1] <= lo;
        prefix[2] <= lo+a[2];
        prefix[3] <= lo+hi;
    end
    for (genvar i=0;i<4;i++)
        assign {hit[i],diff[i]} = {1'b0,residual}-{1'b0,prefix[i]};
endmodule

// Two local quartets followed by a registered cross-quartet sum.
// Earlier prefixes never depend on unused entries in a short tail.
module lane_b_ddr_prefix8 (
    input wire clk,
    input wire [63:0] mass [8],
    input wire [63:0] residual,
    output wire [7:0] hit,
    output wire [63:0] diff [8],
    output logic [63:0] weight [8]
);
    logic [63:0] pair_sum [4],a [8],q [8],local_sum [8],prefix [8];
    always_ff @(posedge clk) begin
        for (int i=0;i<4;i++) pair_sum[i] <= mass[2*i]+mass[2*i+1];
        for (int b=0;b<2;b++) begin
            local_sum[4*b] <= a[4*b];
            local_sum[4*b+1] <= pair_sum[2*b];
            local_sum[4*b+2] <= pair_sum[2*b]+a[4*b+2];
            local_sum[4*b+3] <= pair_sum[2*b]+pair_sum[2*b+1];
        end
        for (int i=0;i<8;i++) begin
            a[i] <= mass[i];
            q[i] <= a[i];
            weight[i] <= q[i];
            prefix[i] <= i<4 ? local_sum[i] : local_sum[3]+local_sum[i];
        end
    end
    for (genvar i=0;i<8;i++)
        assign {hit[i],diff[i]} = {1'b0,residual}-{1'b0,prefix[i]};
endmodule

// After drain, walk up to 64 group sums then up to 64 exact masses via
// the repair RAM's idle read port. Signed deltas are applied modulo 2^64
// under the repair engine's checked global sum. No stale DDR tree copies.
module lane_b_ddr_cold #(parameter bit PIPE=0, WIDE=0, PAIR=0, QUAD=0, BURST=0, II2=0, COMPACT=0, GUARD=0, PARALLEL=0) (
    output wire mass_en,
    output wire can_start,reserve,
    output wire [3:0] result_slot,
    input wire clk,rst,init,load,
    input wire [11:0] addr,
    input wire [31:0] value,
    input wire [63:0] data,
    input wire patch,
    input wire [18:0] leaf,
    input wire [63:0] delta,
    input wire [15:0] missed,
    output logic [3:0] slot,
    input wire [70:0] entry,
    input wire launch,
    output logic request,
    output logic [15:0] rx,
    output logic [15:0] lookup,
    input wire [63:0] mass,mass_odd,
    input wire [127:0] mass_high,
    input wire [255:0] mass_upper,
    output logic [63:0] selected,
    output logic fault,
    input wire [6:0] hist_addr,
    output wire [31:0] histogram
);
    typedef enum logic [2:0] {IDLE,PICK,BEGIN_GROUP,GROUPS,LEAVES} phase_t;
    phase_t phase;
    logic [15:0] first [128];
    logic single_group [128];
    logic [31:0] counts [128];
    logic [6:0] page;
    logic [5:0] group_idx;
    assign histogram = counts[hist_addr];
    wire map = load && addr==30;
    always_ff @(posedge clk) begin
        if (map && GUARD) single_group[value[22:16]] <= value[23];
        if (map) first[value[22:16]] <= PIPE ? value[15:0] : {1'b0,value[14:0]};
        if (map || phase==BEGIN_GROUP)
            counts[map ? value[22:16] : page] <= map ? 0 : counts[page]+1;
    end
    logic [63:0] change_q,change_qq,revised;
    localparam int SHIFT = BURST ? 3 : QUAD ? 2 : PAIR ? 1 : 0;
    localparam int WORDS = 1 << SHIFT;
    wire [63:0] totals_q [WORDS];
    wire [63:0] b = totals_q[0];
    wire [63:0] b_odd;
    logic [2:0] parity,parity_q;
    logic [12:0] dest,dest_q;
    logic [2:0] updating;
    wire fill = load && addr==31;
    wire [12:0] read_g = patch ? leaf[18:6] : {page,group_idx};
    wire [12:0] commit_group = II2 ? dest_q : dest;
    wire [12:0] write_g = fill ? value[12:0] : commit_group;
    if (!COMPACT) for (genvar p=0;p<WORDS;p++) begin : totals
        (* ram_style="block" *) logic [63:0] sums [8192/WORDS];
        logic [63:0] a,q,forwarded;
        logic bypass,early_bypass;
        always_ff @(posedge clk) begin
            a <= sums[read_g[12:SHIFT]];
            // At interval three a patch may read the very group
            // being written. Forward its new total past the RAM read.
            // At interval two the next patch reads one cycle before
            // writeback. revised is available at its second read stage.
            early_bypass <= patch && updating[1] && read_g==dest;
            bypass <= patch && updating[2] && read_g==commit_group;
            forwarded <= revised;
            q <= II2 && early_bypass ? revised : BURST && bypass ? forwarded : a;
            if ((fill || updating[2]) && ((write_g & (WORDS-1))==p))
                sums[write_g[12:SHIFT]] <= fill ? data : revised;
        end
        assign totals_q[p] = q;
    end
    if (PAIR) assign b_odd = totals_q[1];
    else assign b_odd = 0;
    always_ff @(posedge clk) begin
        parity <= read_g[2:0] & (WORDS-1);
        parity_q <= parity;
        if (patch) dest <= leaf[18:6];
        dest_q <= dest;
        change_q <= delta;
        change_qq <= change_q;
        revised <= totals_q[parity_q]+change_qq;
        updating <= rst ? 0 : {updating[1:0],patch};
    end

    if (WIDE) begin : tandem
        // The two memories have independent ports. Pass one resolved
        // group across a holding stage while scanning the prior leaf.

        assign reserve = phase==PICK;
        logic [2:0] gv;
        logic [4:0] mv;
        logic [63:0] gr,lr,gw,lw;
        logic [15:0] row,start;
        logic [5:0] gi,li;
        logic active,gerror,lerror;
        logic [3:0] owner;
        assign mass_en = active;
        wire take = phase==LEAVES && !active;
        assign can_start = phase==IDLE || (BURST && take);
        assign result_slot = owner;
        assign fault = gerror || lerror;
        if (BURST) begin : eight
            localparam integer GW = COMPACT ? 16 : 8;
            localparam integer GL = COMPACT ? 6 : 5;
            logic [GL-1:0] gvalid;
            logic [6:0] lvalid;
            wire [GW-1:0] gh;
            wire [7:0] lh;
            wire [63:0] gd [GW],ld [8],weight [8],m [8];
            wire [511:0] line = {mass_upper,mass_high,mass_odd,mass};
            for (genvar k=0;k<8;k++) begin : mask
                assign m[k] = !lvalid[4] && start[2:0]>k ? 64'd0 : line[k*64 +: 64];
            end
            if (COMPACT) begin : packed_groups
                lane_b_compact_groups #(.GUARD(GUARD),.PARALLEL(PARALLEL)) sums (.clk,.rst,.init,.map,.fill,.patch,.value,.data,.delta,
                    .pick(phase==PICK),.prefetch_page(entry[70:64]),
                    .scanning(phase==BEGIN_GROUP || phase==GROUPS),
                    .read_g,.residual(gr),.hit(gh),.diff(gd));
            end else lane_b_ddr_prefix8 groups (.clk,.mass(totals_q),.residual(gr),.hit(gh),.diff(gd),.weight());
            lane_b_ddr_prefix8 leaves (.clk,.mass(m),.residual(lr),.hit(lh),.diff(ld),.weight);
            function automatic [2:0] earliest(input logic [7:0] hits);
                earliest=7;
                for (int k=6;k>=0;k--) if (hits[k]) earliest=k[2:0];
            endfunction
            logic [$clog2(GW)-1:0] group_lane;
            logic [63:0] rem [GW];
            wire [15:0] base = row+{group_lane,6'b0};
            wire [12:0] word_index = start[15:3]+li;
            wire [2:0] winner = earliest(lh);
            always_ff @(posedge clk) begin
                // Start prefetch two clocks early. PICK supplies the page
                // index, BEGIN_GROUP reads its first row while the block
                // start and histogram are being accessed.
                gvalid <= {gvalid[GL-2:0],phase==GROUPS || (GUARD && (phase==PICK || phase==BEGIN_GROUP))};
                if (rst || init) begin
                    phase <= IDLE;
                    gvalid <= 0;
                    gerror <= 0;
                end else if (launch) begin
                    gvalid <= 0; // discard the previous search's speculative reads
                    // Transfer the previous search to the leaf stage and
                    // accept a different stream on this same clock.
                    for (int i=15;i>=0;i--) if (missed[i]) slot <= i[3:0];
                    phase <= PICK;
                end else case (phase)
                    PICK: begin
                        {page,gr} <= entry;
                        group_idx <= 0;
                        gi <= 0;
                        phase <= BEGIN_GROUP;
                    end
                    BEGIN_GROUP: begin
                        row <= first[page];
                        if (GUARD && single_group[page]) begin
                            group_lane <= 0;
                            rem[0] <= gr;
                            phase <= LEAVES;
                        end else phase <= GROUPS;
                    end
                    GROUPS: begin
                        group_idx <= group_idx+GW;
                        if (gvalid[GL-1]) begin
                            rem[0] <= gr;
                            for (int i=1;i<GW;i++) rem[i] <= gd[i-1];
                            if (|gh) begin
                                if (COMPACT && !(|gh[7:0]))
                                    group_lane <= {1'b1,earliest(gh[GW-1 -: 8])};
                                else group_lane <= earliest(gh[7:0]);
                                phase <= LEAVES;
                            end else if (gi==64/GW-1) gerror <= 1;
                            else begin
                                row <= row+64*GW;
                                gr <= gd[GW-1];
                                gi <= gi+1'b1;
                            end
                        end
                    end
                    LEAVES: if (take) phase <= IDLE;
                    default: phase <= IDLE;
                endcase
            end
            always_ff @(posedge clk) begin
                lvalid <= {lvalid[5:0],active};
                request <= 0;
                if (rst || init) begin
                    lvalid <= 0;
                    active <= 0;
                    lerror <= 0;
                end else if (take) begin
                    lvalid <= 0;
                    active <= 1;
                    owner <= slot;
                    start <= base;
                    lookup <= {base[15:3],3'b000};
                    lr <= rem[group_lane];
                    li <= 0;
                end else if (active) begin
                    lookup <= lookup+8;
                    if (lvalid[6]) begin
                        if (|lh) begin
                            if (li==8 && winner>=start[2:0]) lerror <= 1;
                            else begin
                                selected <= weight[winner];
                                rx <= {word_index,winner};
                                request <= 1;
                            end
                            active <= 0;
                        end else if (li==(start[2:0]==0 ? 7 : 8)) lerror <= 1;
                        else begin
                            lr <= ld[7];
                            li <= li+1'b1;
                        end
                    end
                end
            end
        end else if (QUAD) begin : four
            // Scan aligned groups and leaves. Build four ordered prefixes in
            // two pipelined adder stages, never materializing a second tree.
            logic [3:0] gvalid;
            logic [5:0] lvalid;
            wire [3:0] gh,lh;
            wire [63:0] gd [4],ld [4],weight [4];
            wire [63:0] m [4];
            wire [255:0] line = {mass_high,mass_odd,mass};
            for (genvar k=0;k<4;k++) begin : mask
                // Lookup is rounded down. Suppress the preceding page's
                // words only on the first return from the four-stage RAM.
                assign m[k] = !lvalid[4] && start[1:0]>k ? 64'd0 : line[k*64 +: 64];
            end
            lane_b_ddr_prefix groups (.clk,.mass(totals_q),.residual(gr),.hit(gh),.diff(gd),.weight());
            lane_b_ddr_prefix leaves (.clk,.mass(m),.residual(lr),.hit(lh),.diff(ld),.weight);
            // Register every group remainder before choosing the winner.
            // This also preserves the decision while the leaf stage is busy.
            logic [1:0] group_lane;
            logic [63:0] rem [4];
            wire [15:0] base = row+{group_lane,6'b0};
            wire [13:0] word_index = start[15:2]+li;
            wire [1:0] winner = lh[0] ? 0 : lh[1] ? 1 : lh[2] ? 2 : 3;
            always_ff @(posedge clk) begin
                gvalid <= {gvalid[2:0],phase==GROUPS};
                if (rst || init) begin
                    phase <= IDLE;
                    gvalid <= 0;
                    gerror <= 0;
                end else case (phase)
                    IDLE: if (launch) begin
                        for (int i=15;i>=0;i--) if (missed[i]) slot <= i[3:0];
                        phase <= PICK;
                    end
                    PICK: begin
                        {page,gr} <= entry;
                        group_idx <= 0;
                        gi <= 0;
                        phase <= BEGIN_GROUP;
                    end
                    BEGIN_GROUP: begin
                        row <= first[page];
                        phase <= GROUPS;
                    end
                    GROUPS: begin
                        group_idx <= group_idx+4;
                        if (gvalid[3]) begin
                            rem[0] <= gr;
                            for (int i=1;i<4;i++) rem[i] <= gd[i-1];
                            if (|gh) begin
                                group_lane <= gh[0] ? 0 : gh[1] ? 1 : gh[2] ? 2 : 3;
                                phase <= LEAVES;
                            end else if (gi==15) gerror <= 1;
                            else begin
                                row <= row+256;
                                gr <= gd[3];
                                gi <= gi+1'b1;
                            end
                        end
                    end
                    LEAVES: if (take) phase <= IDLE;
                    default: phase <= IDLE;
                endcase
            end
            always_ff @(posedge clk) begin
                lvalid <= {lvalid[4:0],active};
                request <= 0;
                if (rst || init) begin
                    lvalid <= 0;
                    active <= 0;
                    lerror <= 0;
                end else if (take) begin
                    lvalid <= 0;
                    active <= 1;
                    owner <= slot;
                    start <= base;
                    lookup <= {base[15:2],2'b00};
                    lr <= rem[group_lane];
                    li <= 0;
                end else if (active) begin
                    lookup <= lookup+4;
                    if (lvalid[5]) begin
                        if (|lh) begin
                            // Only the low start[1:0] lanes of a 17th
                            // read belong to the selected 64-leaf group.
                            if (li==16 && winner>=start[1:0]) lerror <= 1;
                            else begin
                                selected <= weight[winner];
                                rx <= {word_index,winner};
                                request <= 1;
                            end
                            active <= 0;
                        end else if (li==(start[1:0]==0 ? 15 : 16)) lerror <= 1;
                        else begin
                            lr <= ld[3];
                            li <= li+1'b1;
                        end
                    end
                end
            end
        end else begin : narrow
        // Compare the residual with both inclusive prefixes in parallel.
        // A partial final pair may contain stale data. The first match
        // always wins, including when the unused second word is unknown.
        logic [63:0] gsum,lsum,lodd;
        wire [64:0] ge = {1'b0,gr}-{1'b0,gw};
        wire [64:0] gd = {1'b0,gr}-{1'b0,gsum};
        wire [64:0] le = {1'b0,lr}-{1'b0,lw};
        wire [64:0] ld = {1'b0,lr}-{1'b0,lsum};
        // For odd starts, mask the predecessor in the first aligned
        // read. The 64th leaf then lives in the 33rd pair.
        wire [63:0] even_mass = PAIR && start[0] && !mv[4] ? 64'd0 : mass;
        wire [14:0] pair_index = start[15:1]+li;
        always_ff @(posedge clk) begin
            gw <= b;
            gsum <= b+b_odd;
            gv <= {gv[1:0],phase==GROUPS};
            if (rst || init) begin
                phase <= IDLE;
                gv <= 0;
                gerror <= 0;
            end else case (phase)
                IDLE: if (launch) begin
                    for (int i=15;i>=0;i--) if (missed[i]) slot <= i[3:0];
                    phase <= PICK;
                end
                PICK: begin
                    {page,gr} <= entry;
                    group_idx <= 0;
                    gi <= 0;
                    phase <= BEGIN_GROUP;
                end
                BEGIN_GROUP: begin
                    row <= first[page];
                    phase <= GROUPS;
                end
                GROUPS: begin
                    group_idx <= group_idx+(PAIR ? 2 : 1);
                    if (gv[2]) begin
                        if (ge[64] || gd[64]) begin
                            phase <= LEAVES;
                            if (PAIR && !ge[64]) begin
                                row <= row+64;
                                gr <= ge[63:0];
                            end
                        end else if (gi==(PAIR ? 31 : 63)) gerror <= 1;
                        else begin
                            row <= row+(PAIR ? 128 : 64);
                            gr <= gd[63:0];
                            gi <= gi+1'b1;
                        end
                    end
                end
                LEAVES: if (take) phase <= IDLE;
                default: phase <= IDLE;
            endcase
        end
        always_ff @(posedge clk) begin
            lw <= even_mass;
            lodd <= mass_odd;
            lsum <= even_mass+(PAIR ? mass_odd : 64'd0);
            mv <= {mv[3:0],active};
            request <= 0;
            if (rst || init) begin
                mv <= 0;
                active <= 0;
                lerror <= 0;
            end else if (take) begin
                mv <= 0;
                active <= 1;
                owner <= slot;
                start <= row;
                lookup <= PAIR ? {row[15:1],1'b0} : row;
                lr <= gr;
                li <= 0;
            end else if (active) begin
                lookup <= lookup+(PAIR ? 2 : 1);
                if (mv[4]) begin
                    if (le[64] || (ld[64] && !(PAIR && li[5]))) begin
                        selected <= PAIR && !le[64] ? lodd : lw;
                        rx <= PAIR ? {pair_index,!le[64]} : start+li;
                        request <= 1;
                        active <= 0;
                    end else if (li==(PAIR ? (start[0] ? 32 : 31) : 63)) lerror <= 1;
                    else begin
                        lr <= ld[63:0];
                        li <= li+1'b1;
                    end
                end
            end
        end
        end
    end else begin : serial
    assign can_start = 0;
    assign reserve = 0;
    assign result_slot = slot;
    // Align valid and index with two cycles of group RAM or four of mass RAM.
    logic [1:0] gv;
    logic [3:0] mv;
    logic [15:0] row,start;
    logic [5:0] index;
    logic [63:0] residual,weight;
    logic valid;
    wire [64:0] diff = {1'b0,residual}-{1'b0,weight};
    always_ff @(posedge clk) begin
        gv <= {gv[0],phase==GROUPS};
        mv <= {mv[2:0],phase==LEAVES};
        valid <= phase==GROUPS ? gv[1] : mv[3];
        weight <= phase==GROUPS ? b : mass;
        request <= 0;
        if (rst || init) begin
            phase <= IDLE;
            fault <= 0;
            gv <= 0;
            mv <= 0;
            valid <= 0;
        end else case (phase)
            IDLE: if (launch) begin
                for (int i=15;i>=0;i--) if (missed[i]) slot <= i[3:0];
                phase <= PICK;
            end
            PICK: begin
                {page,residual} <= entry;
                group_idx <= 0;
                index <= 0;
                phase <= BEGIN_GROUP;
            end
            BEGIN_GROUP: begin
                // A new search may start while the previous leaf pipeline
                // is draining. Ignore its final weight at the group boundary.
                valid <= 0;
                row <= first[page];
                phase <= GROUPS;
            end
            GROUPS,LEAVES: begin
                group_idx <= group_idx+1'b1;
                lookup <= lookup+1'b1;
                if (valid) begin
                    if (diff[64]) begin
                        if (phase==GROUPS) begin
                            start <= row;
                            lookup <= row;
                            index <= 0;
                            valid <= 0;
                            phase <= LEAVES;
                        end else begin
                            selected <= weight;
                            rx <= start+index;
                            request <= 1;
                            phase <= IDLE;
                        end
                    end else if (&index) begin
                        fault <= 1;
                        phase <= IDLE;
                    end else begin
                        row <= row+64;
                        residual <= diff[63:0];
                        index <= index+1'b1;
                    end
                end
            end
            default: phase <= IDLE;
        endcase
    end
    end
endmodule
// Each row of 16 group totals covers 1,024 reactions. Starting a
// page at floor(first/1024)+page leaves room for its partial last row.
// At 61,440 reactions and 128 pages every live row fits in 188 words.
// Each bank accepts one forwarded patch every two clocks.
module lane_b_compact_groups #(parameter bit GUARD=0, PARALLEL=0) (
    input wire pick, scanning,
    input wire [6:0] prefetch_page,
    input wire clk, rst, init, map, fill, patch,
    input wire [31:0] value,
    input wire [63:0] data, delta, residual,
    input wire [12:0] read_g,
    output wire [15:0] hit,
    output wire [63:0] diff [16]
);
    logic [7:0] bases [128];
    wire [12:0] address = fill ? value[12:0] : read_g;
    logic [7:0] row, row1, row2;
    logic [3:0] pending;
    logic scan_q;
    wire next_row = scanning && |pending;
    logic [3:0] column;
    logic [63:0] value_q, change;
    logic patch_q, fill_q;
    always_ff @(posedge clk) begin
        if (map) bases[value[22:16]] <= {1'b0,value[22:16]} + value[15:10];
        // At most four rows. The first valid total covering the
        // residual wins, so speculative reads can stop after row 3.
        pending <= pick ? 4'b1111 : {1'b0,pending[3:1]};
        scan_q <= next_row;
        if (GUARD && pick) row <= bases[prefetch_page];
        else if (GUARD && next_row) row <= row+1'b1;
        else row <= bases[address[12:6]] + address[5:4];
        row1 <= row;
        row2 <= row1;
        column <= address[3:0];
        patch_q <= !rst && !init && patch;
        fill_q <= !rst && !init && fill;
        value_q <= fill ? data : delta;
        change <= value_q;
    end
    wire [63:0] sums [16];
    for (genvar p=0;p<16;p++) begin : banks
        (* ram_style="distributed" *) logic [63:0] ram [256];
        logic [63:0] a, revised, forwarded;
        logic bypass, adjacent, update, commit;
        always_ff @(posedge clk) begin
            if (!GUARD || next_row || patch_q) a <= ram[row];
            adjacent <= update && row==row1;
            bypass <= commit && row==row2;
            forwarded <= revised;
            update <= !rst && !init && patch_q && column==p;
            commit <= !rst && !init && update;
            if (update) revised <= (PARALLEL && adjacent ? revised : bypass ? forwarded : a)+change;
            if (fill_q && column==p) ram[row] <= value_q;
            else if (commit) ram[row2] <= revised;
        end
        assign sums[p] = a;
    end
    // Pipelined inclusive scan. Invalid trailing groups never affect
    // an earlier prefix, even when the next page has already been filled.
    logic [63:0] acc [4][16];
    for (genvar k=0;k<16;k++) begin : scan
        always_ff @(posedge clk) begin
            if (!GUARD || scan_q) begin
                if (k==0) acc[0][k] <= sums[k];
                else acc[0][k] <= sums[k]+sums[k-1];
            end
        end
        for (genvar j=1;j<4;j++) begin : level
            always_ff @(posedge clk) begin
                if (k<(1<<j)) acc[j][k] <= acc[j-1][k];
                else acc[j][k] <= acc[j-1][k]+acc[j-1][k-(1<<j)];
            end
        end
        assign {hit[k],diff[k]} = {1'b0,residual}-{1'b0,acc[3][k]};
    end
endmodule
`default_nettype wire
