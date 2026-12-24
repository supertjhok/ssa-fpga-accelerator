// DDR-backed W7. At most one proposal per live slot in a burst.
// Stop before reissuing a dirty slot. A cold selection saves its residual
// and third draw until HP0 or the PS supplies a descriptor and upper mass.
`default_nettype none
module lane_b_ddr #(parameter logic [31:0] IMAGE_ID=32'h55B80101, parameter bit AUTO=0, HP=0, MIG=0, PIPE=0, FLOW=0, WIDE=0, PREFETCH=0, PAIR=0, QUAD=0, BURST=0, II2=0, WINDOW=0, COMPACT=0, GUARD=0, EXT=0, SPARSE=0, OVERLAP=0, PARALLEL=0, THIN=0, OFFSET=0, RESTORE=0, RAPID=0) (
    output wire dram_req,dram_wr,
    output wire hold_reads,
    output wire [15:0] dram_line,
    output wire [255:0] dram_payload,
    input wire [255:0] dram_result,
    input wire dram_ack,dram_bad,dram_ready,
    input wire [31:0] thermal,
    output wire recal,
    input wire clk, rst, bus_we, bus_re,
    input wire [11:0] bus_addr,
    input wire [31:0] bus_wdata,
    output logic [31:0] bus_rdata,
    output logic bus_rvalid,
    output wire [31:0] hp_araddr,
    output wire [7:0] hp_arlen,
    output wire hp_arvalid,hp_rready,
    input wire hp_arready,hp_rlast,hp_rvalid,
    input wire [63:0] hp_rdata,
    input wire [1:0] hp_rresp
);
    typedef enum logic [2:0] {IDLE, ISSUE, DRAIN, CHECK, COLD, SERVICE, WAIT_HP} state_t;
    state_t state;
    logic [6:0] delay_count;
    logic [3:0] cursor;
    logic [4:0] slots;
    logic [15:0] disabled_slots, dirty, missed;
    localparam int A = EXT ? 12 : 11, F = A+1, SEL = 4*A+32;
    localparam int CACHE = PIPE ? 5 : 4;
    logic [31:0] candidates, events, selections [CACHE];
    logic fault;
    logic [191:0] data;
    logic [63:0] total, horizon;
    logic [6:0] scale;
    logic sparse_bounds;
    logic [7:0] pins [CACHE];
    logic [A-1:0] species;
    wire loading,cfg_we,hp_fault,cold_fault,hp_replay;
    wire edge_req,meta_req;
    wire [2:0] peak_meta;
    wire [31:0] repair_profile [8];
    wire [31:0] block_profile,zero_bypasses,zero_patches,adjacent_issues;
    wire [31:0] mixed_reads,meta_stalls;
    wire [15:0] meta_line;
    logic [31:0] meta_reads,early_searches,across_rounds;
    wire [13:0] edge_line;
    logic [31:0] edge_reads;
    wire mem_error = MIG && dram_ack && dram_bad;
    wire [5:0] cfg_addr;
    wire [31:0] cfg_data,hp_reads,histogram;
    wire [3:0] hp_slot;
    wire [15:0] hp_lookup;
    wire mass_en;
    wire [191:0] hp_record;
    wire init;
    logic [2:0] outstanding,peak;
    // Keep the mailbox busy until all reads retire, including after faults.
    wire busy = state != IDLE || loading || (PIPE && |outstanding);
    always_ff @(posedge clk) begin
        if (rst || init) begin outstanding <= 0; peak <= 0; end
        else if (PIPE) begin
            if (outstanding>peak) peak <= outstanding;
            case ({dram_req && !dram_wr,dram_ack && !loading})
                2'b10: outstanding <= outstanding+1'b1;
                2'b01: outstanding <= outstanding-1'b1;
                default: ;
            endcase
        end
    end
    wire direct = bus_we && !busy;
    // HP setup has a dedicated write port. GP0 only stages a new total,
    // launches the job and selects the species during final readout.
    logic [63:0] gp_total;
    wire load = HP ? cfg_we : direct;
    wire [11:0] op_addr = HP ? {6'd0,cfg_addr} : bus_addr;
    wire [31:0] op_data = HP ? cfg_data : bus_wdata;
    assign init = load && op_addr == 1;
    wire seed = load && op_addr == 2;
    wire set_x = load && op_addr == 3;
    wire set_bounds = load && op_addr == 4;
    wire auto_patch,auto_range,auto_restart,auto_fault,fetch;
    wire [4:0] scan_slot;
    wire [A-1:0] auto_species;
    wire [47:0] limits_new;
    wire [63:0] new_mass,delta,peek_mass,peek_odd;
    wire [127:0] peek_high;
    wire [255:0] peek_upper;
    wire [18:0] leaf;
    wire [31:0] pauses,scans,updates,patches,cycles;
    wire [127:0] stale;
    wire range_we = auto_range || set_bounds;
    wire [A-1:0] range_addr = auto_range ? auto_species : op_data[A-1:0];
    wire [47:0] range_data = auto_range ? limits_new : data[47:0];
    wire patch = AUTO ? auto_patch : load && op_addr == 8;
    wire [18:0] key = AUTO ? leaf : op_data[18:0];
    wire [63:0] change = AUTO ? delta : data[63:0];
    wire start = direct && bus_addr == 10;
    wire resume_job = !HP && direct && bus_addr == 11;
    wire replay = HP ? hp_replay : load && op_addr == 12;
    wire [3:0] replay_slot = HP ? hp_slot : op_data[3:0];
    wire [63:0] done, r3, arrival;
    wire complete = &(done[15:0] | disabled_slots);
    wire begin_rowset = AUTO && state==CHECK && !fault && !complete && !missed && dirty[cursor];
    assign recal = MIG && direct && bus_addr==133 && bus_wdata==32'h52454341;
    // v15 starts a cold search once all hot descriptors have entered
    // acceptance. Distinct slots can overlap, but drain the final replay
    // before changing any bound or reissuing a slot.
    wire overlap = MIG && ((state==DRAIN && delay_count==36) || state==COLD);
    wire [15:0] todo;
    wire more_reads;
    // The group/leaf engines run independently of resident selection.
    // A credit covers a whole search, from initial pick to actual replay.
    // Hold checked responses at the clock crossing until the hot burst
    // clears the population port. Leave one slot free in each eight-entry CDC ring.
    assign hold_reads = WIDE && (state==ISSUE || state==DRAIN);
    wire early = (state==ISSUE || state==DRAIN || state==WAIT_HP) && more_reads;
    wire launch = HP && (WIDE ? early :
                  (state==CHECK || overlap || (PIPE && state==WAIT_HP && more_reads)))
                  && !fault && !complete && |todo;
    wire last_replay = !(|(missed & ~(16'b1<<replay_slot)));
    // A slot's previous commit reaches dirty at +92. A new round
    // starts at +50 and retires its draw at +95. No speculative turn
    // changes RNG/time, counters, memory requests or population RAM.
    // v40 starts another round after 42 clocks and retires at +51.
    // The preceding writeback is visible at +92, before the +93 check.
    // Time is read at +27 (after the preceding +51 retirement), while
    // the speculative stream comes from the preceding draw at +4.
    localparam int PERIOD=RAPID ? 42 : 50, DECIDE=RAPID ? 51 : 45;
    localparam int ACCOUNT=FLOW ? DECIDE : 30;
    logic [5:0] phase;
    logic padding;
    wire last_turn = cursor+5'd1 == slots;
    wire turn = state==ISSUE && (!FLOW || (phase < slots && !padding));
    wire issue = turn && (FLOW || !dirty[cursor]) && !done[cursor] && !fault;
    wire terminal;
    wire signed [129:0] target;
    localparam int META=56;
    logic [META-1:0] valid;
    wire [3:0] tag [META+1];
    assign tag[0] = cursor;
    for (genvar t=1; t<=META; t++) begin : tags
        dly #(.W(4)) d (.clk, .d(tag[t-1]), .q(tag[t]));
    end
    wire [3:0] retiring = tag[ACCOUNT];
    wire blocked = FLOW && valid[DECIDE-1] && (dirty[retiring] || (WIDE && missed[retiring]));
    wire retire = valid[ACCOUNT-1] && (!FLOW || (state==ISSUE && !blocked && !fault &&
                          (!RAPID || !done[retiring])));
    wire round_end;
    dly #(.W(1),.N(DECIDE+1)) end_tag (.clk,.d(turn && last_turn),.q(round_end));
    lane_b_draw #(.RETIRE(FLOW ? DECIDE : 0),.FORWARD(RAPID)) draw (
        .issuing(state==ISSUE),
        .retire,.retire_slot({2'b0,retiring}),.clk, .rst, .init, .seed, .seed_slot(op_data[5:0]),
        .slot({2'b0,cursor}), .data(data[127:0]), .total, .horizon, .scale,
        .valid(valid[29:0]), .t4({2'b0,tag[4]}), .t27({2'b0,tag[27]}),
        .t29({2'b0,tag[29]}), .t30({2'b0,tag[30]}), .done, .r3, .terminal, .target,.arrival);

    always_ff @(posedge clk) begin
        if (load && op_addr >= 16 && op_addr <= 21) data[32*op_addr[2:0] +: 32] <= op_data;
        if (direct && bus_addr == 13) species <= bus_wdata[A-1:0];
        if (direct && bus_addr == 16) gp_total[31:0] <= bus_wdata;
        if (direct && bus_addr == 17) gp_total[63:32] <= bus_wdata;
        if (init) begin
            slots <= op_data[4:0];
            disabled_slots <= 16'hffff << op_data[4:0];
            scale <= op_data[14:8];
            sparse_bounds <= SPARSE && op_data[15];
            horizon <= data[63:0];
        end
        if (start) total <= HP ? gp_total : data[63:0];
        else if (auto_patch) total <= total+delta;
        if (rst || init) begin
            state <= IDLE;
            cursor <= 0;
            valid <= 0;
            for (int i=0;i<CACHE;i++) pins[i] <= 0;
        end else begin
            valid <= {valid[META-2:0],issue};
            if (FLOW) begin
                // Invalidate the blocked turn and all younger turns.
                valid[DECIDE] <= retire;
                if (state!=ISSUE || phase==PERIOD-1) padding <= 0;
                else if (turn && last_turn) padding <= 1;
                if (state!=ISSUE) phase <= 0;
                else phase <= phase==PERIOD-1 ? 0 : phase+1'b1;
            end
            if (load && op_addr == 9) pins[op_data[10:8]] <= op_data[7:0];
            case (state)
                IDLE: if (replay) begin
                    state <= COLD;
                    delay_count <= 44;
                end else if (start || resume_job) state <= CHECK;
                SERVICE: if (auto_fault || fault) state <= IDLE;
                         else if (auto_restart) state <= CHECK;
                WAIT_HP: if (cold_fault || hp_fault || (PIPE && fault)) state <= IDLE;
                         else if (hp_replay && (!PIPE || last_replay)) begin
                             state <= COLD;
                             delay_count <= 44;
                         end
                CHECK: if (launch) state <= WAIT_HP;
                       else if (begin_rowset) state <= SERVICE;
                       else if (fault || complete || (|missed) || dirty[cursor]) state <= IDLE;
                       else state <= ISSUE;
                ISSUE: if (FLOW) begin
                    // Only the last slot may wrap. On partial restart
                    // pad through the end of the round.
                    if (turn) cursor <= last_turn ? 0 : cursor+1'b1;
                    if (blocked || fault || complete || (round_end && (WIDE ? missed[0] : |missed))) begin
                        state <= DRAIN;
                        delay_count <= RAPID ? 45 : 54;
                        if (blocked) cursor <= retiring;
                        else cursor <= 0;
                    end
                end else begin
                    if (!dirty[cursor] && !fault) cursor <= cursor+5'd1 == slots ? 0 : cursor+1'b1;
                    if (dirty[cursor] || cursor+5'd1 == slots || fault) begin
                        state <= DRAIN;
                        delay_count <= 98;
                    end
                end
                DRAIN, COLD: if (WIDE ? (overlap && |missed) : launch) state <= WAIT_HP;
                             else if (delay_count != 0) delay_count <= delay_count-1'b1;
                             else state <= !HP && state == COLD ? IDLE : CHECK;
                default: state <= IDLE;
            endcase
        end
    end

    wire [6:0] block_id;
    wire [63:0] residual;
    wire root_valid;
    lane_b_select #(.DEPTH(7),.LATE_MUX(HP),.II2(II2),.PARALLEL(PARALLEL)) root (.clk, .reset(rst),
        .wr_valid(load && op_addr == 5), .wr_ready(), .wr_node(op_data[6:0]),
        .wr_left(data[63:0]), .patch, .leaf(key[18:12]), .delta(change),
        .valid(valid[13]), .ready(), .target(target[127:64]), .out_valid(root_valid),
        .reaction(block_id), .remainder(residual));

    wire [CACHE-1:0] match_pin;
    wire [191:0] cached [CACHE];
    for (genvar b=0; b<CACHE; b++) begin : cache
        assign match_pin[b] = pins[b] == {1'b1,block_id};
        wire update = patch && pins[b] == {1'b1,key[18:12]};
        wire fill = load && op_data[14:12] == b;
        wire [11:0] index;
        lane_b_select #(.LATE_MUX(HP),.II2(II2),.PARALLEL(PARALLEL)) sel (.clk, .reset(rst), .wr_valid(fill && op_addr == 6),
            .wr_ready(), .wr_node(op_data[11:0]), .wr_left(data[63:0]),
            .patch(update), .leaf(key[11:0]), .delta(change),
            .valid(root_valid && match_pin[b]), .ready(), .target(residual),
            .out_valid(), .reaction(index), .remainder());
        (* ram_style="block" *) logic [127:0] desc [4096];
        (* ram_style="block" *) logic [63:0] masses [4096];
        logic [11:0] rd;
        logic [191:0] q, held;
        always_ff @(posedge clk) begin
            if (fill && op_addr == 7) desc[op_data[11:0]] <= data[127:0];
            if ((fill && (op_addr == 7 || (RESTORE && op_addr == 35))) || update)
                masses[update ? key[11:0] : op_data[11:0]] <=
                    update ? (AUTO ? new_mass : data[127:64]) : data[191:128];
            rd <= index; // 53
            q <= {masses[rd],desc[rd]};
            held <= q;
        end
        assign cached[b] = held;
    end
    wire [CACHE-1:0] hit;
    wire [6:0] page;
    wire [63:0] remaining, random3;
    dly #(.W(71+CACHE),.N(2)) dr (.clk, .d({match_pin,block_id,residual}), .q({hit,page,remaining}));
    dly #(.W(64),.N(25)) du (.clk, .d(r3), .q(random3));
    wire [CACHE-1:0] chosen;
    wire [134:0] selection;
    wire finished;
    if (FLOW) begin : delayed_selection
        dly #(.W(136+CACHE),.N(DECIDE-30)) dc (.clk,
            .d({terminal,hit,page,remaining,random3}),.q({finished,chosen,selection}));
    end else assign {finished,chosen,selection} = {terminal,hit,page,remaining,random3};
    wire candidate = retire && !finished;
    wire miss = candidate && !(|chosen);
    logic [70:0] requests [16];
    logic [63:0] pending_draw [16];
    always_ff @(posedge clk) begin
        if (rst || init) begin
            missed <= 0;
            candidates <= 0;
            for (int b=0;b<CACHE;b++) selections[b] <= 0;
        end else begin
            if (replay) missed[replay_slot] <= 0;
            if (candidate) candidates <= candidates+1;
            for (int b=0;b<CACHE;b++) if (candidate && chosen[b]) selections[b] <= selections[b]+1;
            if (miss) begin
                missed[retiring] <= 1;
                requests[retiring] <= selection[134:64];
                pending_draw[retiring] <= selection[63:0];
            end
        end
    end
    wire [2:0] bank;
    dly #(.W(3),.N(25)) db (.clk, .d({PIPE && hit[CACHE-1],hit[3] || hit[2],hit[3] || hit[1]}), .q(bank));
    logic [191:0] selected;
    always_ff @(posedge clk) selected <= cached[bank]; // 56
    wire [63:0] draw_hot;
    wire resident;
    dly #(.W(65),.N(META-30)) dh (.clk, .d({random3,!terminal && |hit}), .q({draw_hot,resident}));
    // Both paths enter the same parameterized species and 24-bit count pipeline.
    logic process_rx;
    logic [3:0] slot;
    logic [63:0] uniform3, mass;
    logic [127:0] descriptor;
    always_ff @(posedge clk) begin
        process_rx <= !rst && (replay || (valid[META-1] && resident));
        slot <= replay ? replay_slot : tag[META];
        uniform3 <= replay ? pending_draw[replay_slot] : draw_hot;
        {mass,descriptor} <= replay ? (HP ? hp_record : data) : selected;
    end

    localparam int READ=7, RATE=READ+1+25, WB=RATE+1;
    wire peek = bus_re && bus_addr[11:4] == 2 && !busy;
    wire [95:0] counts, updated;
    wire [4*A-1:0] addresses;
    wire [3:0] mask, outside, overflow, returned, dest;
    wire rd_ready, wr_ready, result;
    logic commit;
    lane_b_counts #(.A(A),.PIPE_RAM(1)) counts_ram (.clk, .reset(rst),
        .rd_valid(process_rx || peek || fetch), .rd_ready,
        .rd_slot(fetch ? scan_slot[3:0] : peek ? bus_addr[3:0] : slot), .rd_len((peek || fetch) ? 3'd1 : 3'd4),
        .rd_addr(fetch ? {{3*A{1'b0}},auto_species} : peek ? {{3*A{1'b0}},species} : descriptor[4*A-1:0]),
        .out_valid(result), .counts, .out_slot(returned), .wr_valid(commit || set_x), .wr_ready,
        .wr_slot(set_x ? op_data[A +: 4] : dest), .wr_len(set_x ? 3'd1 : 3'd4),
        .wr_addr(set_x ? {{3*A{1'b0}},op_data[A-1:0]} : addresses),
        .wr_data(set_x ? {72'd0,data[23:0]} : updated), .wr_mask(set_x ? 4'd1 : mask));
    wire [127:0] meta;
    dly #(.W(128),.N(READ)) md (.clk, .d(descriptor), .q(meta));
    dly #(.W(4),.N(WB)) dst (.clk, .d(slot), .q(dest));
    wire signed [129:0] threshold;
    wire [63:0] test, actual;
    mulp #(.A(65),.B(65),.STAGES(10)) accept_mul (.clk, .a({1'b0,uniform3}), .b({1'b0,mass}), .p(threshold));
    if (THIN) begin : candidate_time
        // An unused fourth factor selector has its MSB set. Its two
        // low bits carry the class without adding a descriptor word.
        lane_b_thinning sampler (.clk,.load,.addr(op_addr),.value(op_data),.data(data[63:0]),
            .arrival,.retire,.retiring,.slot,.group_id(descriptor[91] ? descriptor[90:89] : 2'b0),
            .threshold10(threshold[127:48]),.test33(test));
    end else dly #(.W(64),.N(RATE-10)) da (.clk, .d(threshold[127:64]), .q(test));
    logic [95:0] factors;
    logic [39:0] coeff;
    logic [READ:0] active;
    always_ff @(posedge clk) begin
        active <= rst ? '0 : {active[READ-1:0],process_rx};
        // A repeated factor follows the preceding copy. Three repeat bits
        // replace eight offset bits so a 12-bit address still fits in 128 bits.
        if (EXT) coeff <= {meta[127:96],
                            meta[95] ? (meta[94] ? (meta[93] ? 2'd3 : 2'd2) : 2'd1) : 2'd0,
                            meta[94] ? (meta[93] ? 2'd2 : 2'd1) : 2'd0,
                            1'b0,meta[93],2'd0};
        else coeff <= meta[127:88];
        for (int i=0;i<4;i++)
            factors[24*i +: 24] <= meta[SEL+2+3*i] ? 24'd1 : counts[24*meta[SEL+3*i +: 2] +: 24];
    end
    wire rate_bad, rate_valid;
    lane_b_rate evaluate (.clk, .reset(rst), .valid(active[READ]), .counts(factors),
        .offsets(coeff[7:0]), .mantissa(coeff[31:8]), .rate_shift(coeff[39:32]),
        .out_valid(rate_valid), .rate(actual), .range_error(rate_bad));
    logic [47:0] bounds [1<<A];
    always_ff @(posedge clk) if (range_we) bounds[range_addr] <= range_data;
    wire [4*F-1:0] record;
    for (genvar i=0;i<4;i++) begin : changes
        wire [A-1:0] addr = meta[A*i +: A];
        wire [7:0] delta = meta[4*A+8*i +: 8];
        logic [24:0] value;
        logic [47:0] limits;
        logic changed, over, out_of_range;
        always_ff @(posedge clk) begin
            value <= {1'b0,counts[24*i +: 24]} + {{17{delta[7]}},delta};
            limits <= bounds[addr];
            changed <= |delta;
            over <= changed && value[24];
            // Only accepted changes mark a slot dirty. Recheck the shared
            // maximum when even the last copy in one slot disappears.
            out_of_range <= changed && (value[23:0] < limits[23:0] || value[23:0] > limits[47:24]
                                       || (SPARSE && sparse_bounds && value[23:0]==0));
        end
        dly #(.W(A),.N(WB-READ)) di (.clk, .d(addr), .q(addresses[A*i +: A]));
        dly #(.W(25),.N(WB-READ-1)) dv (.clk, .d({changed,value[23:0]}), .q({mask[i],updated[24*i +: 24]}));
        dly #(.W(2),.N(WB-READ-2)) de (.clk, .d({over,out_of_range}), .q({overflow[i],outside[i]}));
        assign record[F*i +: F] = {outside[i],addresses[A*i +: A]};
    end
    logic [4*F-1:0] exits [16];
    always_ff @(posedge clk) begin
        commit <= !rst && rate_valid && test < actual;
        if (rst || init) begin
            events <= 0;
            dirty <= 0;
            fault <= 0;
        end else begin
            if (start || auto_restart) dirty <= 0;
            if (mem_error || cold_fault || hp_fault || auto_fault || (fetch && !rd_ready)) fault <= 1;
            if (commit) begin
                events <= events+1;
                if (|outside) begin
                    dirty[dest] <= 1;
                    exits[dest] <= record;
                end
            end
            if ((rate_valid && rate_bad) || (process_rx && (!rd_ready || !mass)) ||
                (commit && (|overflow || !wr_ready)) || (candidate && &candidates) ||
                (replay && !missed[replay_slot])) fault <= 1;
        end
    end

    if (AUTO) begin : automatic_service
        wire [3:0] log_slot;
        // Keep the wide repair RAM write bus local. No setup operation
        // depends on the previous repair write, and the start is via GP0.
        logic table_we;
        logic [11:0] table_addr;
        logic [31:0] table_word;
        logic [191:0] table_data;
        if (HP) begin
            always_ff @(posedge clk) begin
                table_we <= !rst && load;
                table_addr <= op_addr;
                table_word <= op_data;
                table_data <= data;
            end
        end else begin
            assign table_we = load;
            assign table_addr = op_addr;
            assign table_word = op_data;
            assign table_data = data;
        end
        lane_b_ddr_repair #(.HP(HP),.MIG(MIG),.PIPE(PIPE),.WIDE(WIDE),.PREFETCH(PREFETCH),.PAIR(PAIR),.QUAD(QUAD),.BURST(BURST),.II2(II2),.WINDOW(WINDOW),.COMPACT(COMPACT),.GUARD(GUARD),.EXT(EXT),.SPARSE(SPARSE),.OVERLAP(OVERLAP),.PARALLEL(PARALLEL),.RAPID(RAPID)) repair (
            .profile_addr(bus_addr[7:0]),.block_profile,.zero_bypasses,.zero_patches,.adjacent_issues,.mass_en,.sparse_bounds,
            .profile(repair_profile),.peak_meta,.mixed_reads,.meta_stalls,
            .edge_req,.edge_line,.meta_req,.meta_line,.edge_valid(dram_ack && (!WIDE || state==SERVICE)),.edge_data(dram_result),.clk,.rst,.init,.load(table_we),.begin_rowset,.abort_job(fault),
            .bus_addr(table_addr),.bus_wdata(table_word),.hp_lookup,.data(table_data),.dirty,.done(done[15:0]),.cursor,.slots,
            .log_slot,.entry(exits[log_slot]),.fetch,.scan_slot,.result,.returned,
            .value(counts[23:0]),.species(auto_species),.range_we,.range_addr,.high(range_data[47:24]),
            .set_range(auto_range),.limits(limits_new),.restart(auto_restart),.total,
            .patch(auto_patch),.new_mass,.delta,.leaf,.error(auto_fault),
            .pauses,.scans,.updates,.patches,.cycles,.stale,.peek_mass,.peek_odd,.peek_high,.peek_upper);
    end else begin
        assign {auto_patch,auto_range,auto_restart,auto_fault,fetch,scan_slot,auto_species,limits_new,
                new_mass,delta,leaf,pauses,scans,updates,patches,cycles,stale,peek_mass,peek_odd,peek_high,peek_upper} = '0;
    end

    if (HP) begin : direct_ddr
        wire request;
        wire [15:0] rx;
        wire [3:0] search_slot,result_slot;
        wire can_start,reserve;
        wire [63:0] selected_mass;
        wire parity;
        if (PIPE) begin : queue
            // Bound all searches plus ordered descriptor
            // reads. Only the actual replay retires the pending draw.
            logic [15:0] queued;
            logic searching;
            localparam integer Q = BURST ? 8 : 4;
            logic [$clog2(Q)-1:0] head,tail;
            logic [68:0] records [Q];
            assign {hp_slot,parity,hp_record[191:128]} = records[head];
            assign todo = missed & ~queued;
            logic [2:0] credits;
            assign more_reads = WIDE ? (can_start && credits<(BURST ? 7 : 4)) : (!searching && outstanding<4);
            always_ff @(posedge clk) begin
                if (rst || init) credits <= 0;
                else case ({launch,hp_replay})
                    2'b10: credits <= credits+1'b1;
                    2'b01: credits <= credits-1'b1;
                    default: ;
                endcase
            end
            always_ff @(posedge clk) begin
                if (rst || init) begin
                    head <= 0;
                    tail <= 0;
                    queued <= 0;
                    searching <= 0;
                end else begin
                    if (launch) searching <= 1;
                    if (WIDE ? reserve : request) queued[search_slot] <= 1;
                    if (request) begin
                        records[tail] <= {result_slot,rx[0],selected_mass};
                        tail <= tail+1'b1;
                        searching <= 0;
                    end
                    if (hp_replay) begin
                        queued[hp_slot] <= 0;
                        head <= head+1'b1;
                    end
                end
            end
        end else begin
            assign todo = missed;
            assign more_reads = 0;
            assign {hp_slot,parity,hp_record[191:128]} = {search_slot,rx[0],selected_mass};
        end
        lane_b_ddr_cold #(.PIPE(PIPE),.WIDE(WIDE),.PAIR(PAIR),.QUAD(QUAD),.BURST(BURST),.II2(II2),.COMPACT(COMPACT),.GUARD(GUARD),.PARALLEL(PARALLEL)) cold (.mass_en,.can_start,.reserve,.result_slot,.clk,.rst,.init,.load,.addr(op_addr),.value(op_data),.data(data[63:0]),
            .patch(auto_patch),.leaf,.delta,.missed(todo),.slot(search_slot),.entry(requests[search_slot]),
            .launch,.request,.rx,.lookup(hp_lookup),.mass(peek_mass),.mass_odd(peek_odd),.mass_high(peek_high),.mass_upper(peek_upper),.selected(selected_mass),
            .fault(cold_fault),.hist_addr(bus_addr[6:0]),.histogram);
        wire copying,ps_replay,ps_fault;
        wire [15:0] destination;
        wire [31:0] ps_reads;
        wire [127:0] ps_descriptor;
        assign dram_wr = copying;
        assign dram_req = MIG && (copying || (request && (!PIPE || state==WAIT_HP || (WIDE && hold_reads))) || edge_req || meta_req);
        assign dram_line = copying ? destination : meta_req ? meta_line :
                           edge_req ? (WIDE ? 16'd30720 : PIPE ? 16'd20480 : 16'd16384)+edge_line : {1'b0,rx[15:1]};
        logic [31:0] dram_reads;
        always_ff @(posedge clk) begin
            if (rst || init) begin
                edge_reads <= 0;
                dram_reads <= 0;
            end else begin
                if (edge_req) edge_reads <= edge_reads+1;
                if (request) dram_reads <= dram_reads+1;
            end
        end
        assign hp_reads = MIG ? dram_reads : ps_reads;
        assign hp_replay = MIG ? (state==WAIT_HP && dram_ack && !dram_bad) : ps_replay;
        assign hp_record[127:0] = MIG ? (parity ? dram_result[255:128] : dram_result[127:0]) : ps_descriptor;
        assign hp_fault = ps_fault || mem_error;
        lane_b_ddr_hp #(.MIG(MIG),.PIPE(PIPE),.WIDE(WIDE),.OFFSET(OFFSET)) reader (
            .copy(copying),.destination,.buffer_data(dram_payload),.copied(dram_ack),.copy_error(dram_bad),
            .clk,.rst,.wr(direct),.addr(bus_addr),.value(bus_wdata),
            .araddr(hp_araddr),.arlen(hp_arlen),.arvalid(hp_arvalid),.arready(hp_arready),
            .rdata(hp_rdata),.rresp(hp_rresp),.rlast(hp_rlast),.rvalid(hp_rvalid),.rready(hp_rready),
            .cfg_we,.cfg_data,.cfg_addr,.loading,.error(ps_fault),.request(request && !MIG),.rx,.replay(ps_replay),
            .descriptor(ps_descriptor),.reads(ps_reads));
    end else begin
        assign todo = missed;
        assign more_reads = 0;
        assign {dram_wr,dram_req,dram_line,dram_payload} = 0;
        assign {hp_araddr,hp_arlen,hp_arvalid,hp_rready,loading,cfg_we,cfg_addr,cfg_data,hp_fault,
                cold_fault,hp_slot,hp_lookup,hp_record,hp_replay,hp_reads,histogram} = '0;
    end

    // Disjoint cycle totals, reset with the stream state. Exclude HP
    // setup and final readout. A burst can include speculative turns.
    logic [31:0] issuing, draining, waiting, servicing;
    always_ff @(posedge clk) if (FLOW) begin
        if (rst || init) begin
            issuing <= 0; draining <= 0; waiting <= 0; servicing <= 0;
        end else case (state)
            ISSUE: issuing <= issuing+1;
            DRAIN, CHECK: draining <= draining+1;
            WAIT_HP, COLD: waiting <= waiting+1;
            SERVICE: servicing <= servicing+1;
            default: ;
        endcase
    end
    // Count useful overlap separately from the non-overlapping FSM
    // totals. A prior-round miss is pending when a new slot zero retires.
    always_ff @(posedge clk) if (WIDE) begin
        if (rst || init) begin
            meta_reads <= 0; early_searches <= 0; across_rounds <= 0;
        end else begin
            if (meta_req) meta_reads <= meta_reads+1;
            if (launch && state==ISSUE) early_searches <= early_searches+1;
            if (retire && retiring==0 && |missed) across_rounds <= across_rounds+1;
        end
    end
    // First fault of this HP setup/run. Shadow the in-order read queue so
    // a corrupt return is tagged with its own DDR line, not a newer request.
    wire [31:0] snapshot [8];
    if (GUARD) begin : diagnostic
        logic [15:0] lines [8];
        logic [2:0] push, pop;
        logic valid;
        logic [31:0] saved [8];
        wire [11:0] causes = {
            replay && !missed[replay_slot], candidate && &candidates,
            commit && !wr_ready, commit && |overflow, process_rx && !mass,
            process_rx && !rd_ready, rate_valid && rate_bad, fetch && !rd_ready,
            auto_fault, cold_fault, hp_fault && !mem_error, mem_error};
        wire clear = direct && bus_addr==130;
        always_ff @(posedge clk) begin
            if (rst || init || clear) begin
                valid <= 0;
                saved[0] <= 0;
                push <= 0;
                pop <= 0;
            end else begin
                if (dram_req && !dram_wr) begin
                    lines[push] <= dram_line;
                    push <= push+1'b1;
                end
                if (dram_ack && !loading) pop <= pop+1'b1;
                if (!valid && |causes) begin
                    valid <= 1;
                    saved[0] <= {1'b1,dest,slot,replay_slot,cursor,state,causes};
                    saved[1] <= {dram_line,lines[pop]};
                    saved[2] <= {missed,dirty};
                    saved[3] <= candidates;
                    saved[4] <= events;
                    saved[5] <= thermal;
                    saved[6] <= {loading,dram_ack,outstanding,auto_species[10:0],hp_lookup};
                    saved[7] <= {scan_slot,leaf,EXT ? |(auto_species>>11) : 1'b0,7'd0};
                end
            end
        end
        for (genvar i=0;i<8;i++) assign snapshot[i] = saved[i];
    end
    // The ARM samples the completed job before HP0 init clears the maps.
    wire [31:0] restore_word;
    if (RESTORE) begin : restore
        lane_b_restore_map tracker (.clk,.rst,.init,.patch(auto_patch),.key,
            .range_we(auto_range),.species(auto_species),.addr(bus_addr[7:0]),
            .groups(bus_addr[10]),.word(restore_word));
    end else assign restore_word = 0;
    wire [3:0] which = bus_addr[5:2];
    always_ff @(posedge clk) begin
        bus_rvalid <= bus_re && !peek;
        case (bus_addr)
            0: bus_rdata <= IMAGE_ID;
            1: bus_rdata <= {done[15:0],8'd0,cursor,|missed,(fault || hp_fault),complete,busy};
            2: bus_rdata <= {missed,dirty};
            3: bus_rdata <= candidates;
            4: bus_rdata <= events;
            5: bus_rdata <= pauses;
            6: bus_rdata <= scans;
            7: bus_rdata <= updates;
            12: bus_rdata <= patches;
            13: bus_rdata <= cycles;
            26: bus_rdata <= peek_mass[31:0];
            27: bus_rdata <= peek_mass[63:32];
            28,29,30,31: bus_rdata <= stale[32*bus_addr[1:0] +: 32];
            8,9,10,11: bus_rdata <= selections[bus_addr[1:0]];
            default: case (bus_addr[1:0])
                0: bus_rdata <= exits[which][31:0];
                1: bus_rdata <= {9'd0,requests[which][70:64],exits[which][47:32]};
                2: bus_rdata <= requests[which][31:0];
                3: bus_rdata <= requests[which][63:32];
            endcase
        endcase
        if (MIG && bus_addr==133) bus_rdata <= thermal;
        if (MIG && bus_addr==134) bus_rdata <= {31'd0,dram_ready};
        if (MIG && bus_addr==135) bus_rdata <= edge_reads;
        if (PIPE && bus_addr==136) bus_rdata <= selections[CACHE-1];
        if (PIPE && bus_addr==137) bus_rdata <= {29'd0,peak};
        if (FLOW && bus_addr==138) bus_rdata <= issuing;
        if (FLOW && bus_addr==139) bus_rdata <= draining;
        if (FLOW && bus_addr==140) bus_rdata <= waiting;
        if (FLOW && bus_addr==141) bus_rdata <= servicing;
        if (WIDE && bus_addr==142) bus_rdata <= meta_reads;
        if (WIDE && bus_addr==143) bus_rdata <= early_searches;
        if (WIDE && bus_addr==144) bus_rdata <= across_rounds;
        if (PREFETCH && bus_addr==145) bus_rdata <= peak_meta;
        if (PREFETCH && bus_addr==146) bus_rdata <= mixed_reads;
        if (PREFETCH && bus_addr==147) bus_rdata <= meta_stalls;
        if (II2) for (int i=0;i<8;i++)
            if (bus_addr==148+i) bus_rdata <= repair_profile[i];
        if (GUARD && bus_addr[11:3]==20) bus_rdata <= snapshot[bus_addr[2:0]];
        if (HP && bus_addr==128) bus_rdata <= hp_reads;
        if (HP && bus_addr[11:7]==2) bus_rdata <= histogram;
        if (PARALLEL && bus_addr==156) bus_rdata <= zero_bypasses;
        if (PARALLEL && bus_addr==157) bus_rdata <= zero_patches;
        if (PARALLEL && bus_addr==158) bus_rdata <= adjacent_issues;
        if (OVERLAP && bus_addr[11:8]==2) bus_rdata <= block_profile;
        if (RESTORE && (bus_addr[11:8]==4 || bus_addr[11:2]==10'd192))
            bus_rdata <= restore_word;
        if (result && !busy) begin
            bus_rvalid <= 1;
            bus_rdata <= {8'd0,counts[23:0]};
        end
        if (rst) bus_rvalid <= 0;
    end
endmodule
// One independent LUTRAM column per 64-leaf group. A write of 1 is
// idempotent, including adjacent commits to different groups of one block.
// A short setup that overlaps clearing falls back to full affected pages.
module lane_b_restore_map (
    input wire clk,rst,init,patch,range_we,groups,
    input wire [18:0] key,
    input wire [11:0] species,
    input wire [7:0] addr,
    output wire [31:0] word
);
    logic [7:0] clear_row;
    logic fallback,mark;
    logic [12:0] index;
    logic [127:0] bounds;
    wire clearing = !clear_row[7];
    always_ff @(posedge clk) begin
        index <= key[18:6];
        mark <= patch && !rst && !init;
        if (rst || init) begin
            clear_row <= 0;
            fallback <= 0;
            bounds <= 0;
        end else begin
            if (clearing) clear_row <= clear_row+1'b1;
            if (clearing && mark) fallback <= 1;
            if (range_we) bounds[species[11:5]] <= 1;
        end
    end
    wire [63:0] mask;
    for (genvar i=0;i<64;i++) begin : columns
        (* ram_style="distributed" *) logic dirty [128];
        always_ff @(posedge clk)
            if (clearing || (mark && index[5:0]==i))
                dirty[clearing ? clear_row[6:0] : index[12:6]] <= !clearing;
        assign mask[i] = dirty[addr[7:1]];
    end
    assign word = groups ? ((clearing || fallback) ? 32'hffffffff :
                            (addr[0] ? mask[63:32] : mask[31:0])) :
                            bounds[32*addr[1:0] +: 32];
endmodule
`default_nettype wire
