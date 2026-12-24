// v13. Walk the complete dependency index while the proposal pipe is drained.
// The flat mass table covers cold as well as pinned reactions. A dirty bit
// invalidates each affected PS subtree until a miss requires its refresh.
`default_nettype none
module lane_b_ddr_repair #(parameter bit HP=0,MIG=0,PIPE=0,WIDE=0,PREFETCH=0,PAIR=0,QUAD=0,BURST=0,II2=0,WINDOW=0,COMPACT=0, GUARD=0, EXT=0, SPARSE=0, OVERLAP=0, PARALLEL=0, RAPID=0, localparam int A=EXT ? 12 : 11) (
    input wire [7:0] profile_addr,
    output wire [31:0] block_profile,
    output logic [31:0] zero_bypasses,zero_patches,adjacent_issues,
    input wire mass_en, sparse_bounds,
    output logic [31:0] profile [8],
    output logic [31:0] mixed_reads,meta_stalls,
    output logic [2:0] peak_meta,
    output wire edge_req,meta_req,
    output wire [15:0] meta_line,
    output wire [13:0] edge_line,
    input wire edge_valid,
    input wire [255:0] edge_data,
    input wire [15:0] hp_lookup,
    input wire clk,rst,init,load,begin_rowset,abort_job,
    input wire [11:0] bus_addr,
    input wire [31:0] bus_wdata,
    input wire [191:0] data,
    input wire [15:0] dirty,done,
    input wire [3:0] cursor,
    input wire [4:0] slots,
    output logic [3:0] log_slot,
    input wire [4*(A+1)-1:0] entry,
    output wire fetch,
    output logic [4:0] scan_slot,
    input wire result,
    input wire [3:0] returned,
    input wire [23:0] value,
    output logic [A-1:0] species,
    input wire range_we,
    input wire [A-1:0] range_addr,
    input wire [23:0] high,
    output wire set_range,
    output logic [47:0] limits,
    output wire restart,
    input wire [63:0] total,
    output logic patch,
    output logic [63:0] new_mass,delta,
    output logic [18:0] leaf,
    output logic error,
    output logic [31:0] pauses,scans,updates,patches,cycles,
    output logic [127:0] stale,
    output wire [63:0] peek_mass,peek_odd,
    output wire [127:0] peek_high,
    output wire [255:0] peek_upper
);
    typedef enum logic [4:0] {IDLE,CLEAR,NEXT_SLOT,FIELD,MARK,TEST,DROP,SCAN,WAIT_SCAN,
        SCALE,PRODUCT,ADD,WIDEN,WRITE_RANGE,LAUNCH,DRAIN,RESUME,DISCARD} state_t;
    state_t state;
    assign restart = state==RESUME;
    assign fetch = state==SCAN;
    assign set_range = state==WRITE_RANGE;

    // CSR endpoints include 131072, hence 18 bits. Edges name flat reactions.
    logic [35:0] rows [1<<A];
    logic [17:0] pos, limit;
    logic [2:0] gap;
    logic [5:0] drain;
    logic resume_after_drain;
    // v15 fetches a full line of 16 CSR edges only on a line change.
    logic [255:0] edge_buffer;
    logic [63:0] marked;
    // v40 overlaps immutable dependency reads with the population scan.
    // Metadata tokens are still created only for confirmed rows. A skipped
    // sparse row drains its outstanding lines before the banks are reused.
    wire same_upper;
    wire prefetch_start = SPARSE && sparse_bounds ? state==WRITE_RANGE : state==TEST;
    wire prefetch_row = pos<limit && !marked[species[5:0]] && !same_upper;
    wire start_edges = RAPID ? state==TEST : prefetch_start;
    wire need_edges = RAPID ? (pos<limit && !marked[species[5:0]]) : prefetch_row;
    wire pending_edges;
    wire edge_hit;
    // v18 keeps the first six banks of repair records in BRAM. Decode
    // the flat index first. A spill read follows any outstanding edge
    // prefetches, so a single bit distinguishes the two response types.
    wire record_ready;
    wire [106:0] spill_data;
    wire [15:0] issue_id;
    wire use_inline;
    wire issue = state==LAUNCH && gap==0 && edge_hit && record_ready;
    wire edge_reply;
    wire [17:0] ahead;
    wire [255:0] ahead_data;
    wire ahead_valid,read_credit;
    if (PREFETCH) begin : stream
        // The window counts edges, independently of bridge read credits.
        // Keep a wrap bit on both rings, including when every token
        // requests a distinct pair and all responses have arrived.
        localparam integer TW = WINDOW ? 5 : 3;
        // One token per edge, one response per distinct external pair.
        logic [17:0] scan;
        logic scanning,sampled,decoded;
        logic [63:0] section;
        logic [1:0] part;
        logic [15:0] id;
        logic [14:0] prior_tag;
        logic prior_valid;
        logic [TW:0] head,tail;
        logic [1:0] tokens [1<<TW];
        wire full = head[TW-1:0]==tail[TW-1:0] && head[TW]!=tail[TW];
        // Overlap a synchronous escape-bit lookup with the two-clock
        // scanner. Only advance the CSR cursor after token acceptance.
        logic [17:0] pickup;
        logic [15:0] picked;
        logic escape;
        // Elastic pickup and escape lookup can both accept a new edge
        // while the preceding token retires. Hold both on backpressure.
        wire advance_id;
        wire accept_id = !decoded || advance_id;
        wire accept_pick = !sampled || accept_id;
        wire take_pick = scanning && pickup<limit && ahead_valid && accept_pick;
        wire external_id = id>=16'd24576 && (!COMPACT || escape);
        wire distinct_pair = external_id && (!prior_valid || prior_tag!=id[15:1]);
        assign advance_id = decoded && !full && (!distinct_pair || meta_req);
        wire advance = advance_id;
        assign ahead = COMPACT ? pickup : scan;
        if (COMPACT) begin : classify
            (* ram_style="block" *) logic escapes [65536];
            always_ff @(posedge clk) begin
                if (load && bus_addr==24) escapes[bus_wdata[15:0]] <= data[41];
                if (sampled && (!PARALLEL || accept_id)) escape <= escapes[picked];
            end
        end else assign escape = 1;
        logic [16:0] ids [1<<TW];
        assign {use_inline,issue_id} = ids[head[TW-1:0]];

        // Both read types share the same bounded bridge credits. MIG returns
        // them in order. Give dependency lines priority on the request port.
        localparam integer Q = BURST ? 8 : 4;
        logic [Q-1:0] kind;
        logic [$clog2(Q)-1:0] send_ptr,recv_ptr;
        logic [2:0] pending_reads,pending_meta;
        assign read_credit = pending_reads<(BURST ? 7 : 4);
        assign meta_req = decoded && !full && distinct_pair && read_credit &&
                          !edge_req && !abort_job && !error;
        assign meta_line = 16'd33792+id[15:1];
        assign edge_reply = edge_valid && !kind[recv_ptr];
        wire meta_reply = edge_valid && kind[recv_ptr];
        wire sending = edge_req || meta_req;
        always_ff @(posedge clk) begin
            if (rst || init || abort_job || error) begin
                pending_reads <= 0;
                pending_meta <= 0;
                send_ptr <= 0;
                recv_ptr <= 0;
            end else begin
                if (sending) begin
                    kind[send_ptr] <= meta_req;
                    send_ptr <= send_ptr+1'b1;
                end
                if (edge_valid) recv_ptr <= recv_ptr+1'b1;
                case ({sending,edge_valid})
                    2'b10: pending_reads <= pending_reads+1'b1;
                    2'b01: pending_reads <= pending_reads-1'b1;
                    default: ;
                endcase
                case ({meta_req,meta_reply})
                    2'b10: pending_meta <= pending_meta+1'b1;
                    2'b01: pending_meta <= pending_meta-1'b1;
                    default: ;
                endcase
            end
        end

        always_ff @(posedge clk) begin
            section <= ahead_data[64*scan[3:2] +: 64];
            part <= scan[1:0];
            // Register the full edge pick, then check pair reuse and
            // credits. scan stays fixed under downstream backpressure.
            if (COMPACT) begin
                if (sampled && (!PARALLEL || accept_id)) id <= picked;
                if (!PARALLEL || take_pick) picked <= ahead_data[16*pickup[3:0] +: 16];
            end else id <= II2 ? ahead_data[16*scan[3:0] +: 16] : section[16*part +: 16];
            if (rst || init || abort_job || error) begin
                scanning <= 0;
                sampled <= 0;
                decoded <= 0;
                prior_valid <= 0;
                tail <= 0;
            end else if (prefetch_start) begin
                scanning <= prefetch_row;
                scan <= pos;
                pickup <= pos;
                sampled <= 0;
                decoded <= 0;
            end else begin
                if (PARALLEL) begin
                    if (take_pick) pickup <= pickup+1'b1;
                    if (accept_pick) sampled <= take_pick;
                    if (accept_id) decoded <= sampled;
                end else if (COMPACT) begin
                    sampled <= scanning && pickup<limit && ahead_valid && !sampled && (!decoded || advance);
                    if (sampled) pickup <= pickup+1'b1;
                    decoded <= sampled || (decoded && !advance);
                end else begin
                    sampled <= scanning && ahead_valid && !advance && !full;
                    decoded <= (II2 ? scanning && ahead_valid : sampled) && !advance;
                end
                if (advance) begin
                    ids[tail[TW-1:0]] <= {!external_id && id>=24576,id};
                    tokens[tail[TW-1:0]] <= {distinct_pair,id[0]};
                    tail <= tail+1'b1;
                    scan <= scan+1'b1;
                    scanning <= scan+1'b1<limit;
                    if (external_id) begin
                        prior_valid <= 1;
                        prior_tag <= id[15:1];
                    end
                end
            end
        end

        // A response always has a reserved token until it is consumed.
        // The next half of the same pair reuses the last retired line.
        logic [TW:0] produced,consumed;
        (* ram_style="distributed" *) logic [255:0] replies [1<<TW];
        logic [255:0] previous;
        wire [1:0] token = tokens[head[TW-1:0]];
        wire [255:0] line = token[1] ? replies[consumed[TW-1:0]] : previous;
        assign spill_data = token[0] ? line[234:128] : line[106:0];
        assign record_ready = head!=tail && (!token[1] || produced!=consumed);
        always_ff @(posedge clk) begin
            if (rst || init || abort_job || error) begin
                head <= 0;
                produced <= 0;
                consumed <= 0;
            end else begin
                if (meta_reply) begin
                    replies[produced[TW-1:0]] <= edge_data;
                    produced <= produced+1'b1;
                end
                if (issue) begin
                    head <= head+1'b1;
                    if (token[1]) begin
                        previous <= line;
                        consumed <= consumed+1'b1;
                    end
                end
            end
        end
        always_ff @(posedge clk) begin
            if (rst || init) begin
                peak_meta <= 0;
                mixed_reads <= 0;
                meta_stalls <= 0;
            end else begin
                if (pending_meta>peak_meta) peak_meta <= pending_meta;
                if ((meta_req && pending_reads!=pending_meta) || (edge_req && |pending_meta))
                    mixed_reads <= mixed_reads+1'b1;
                if (state==LAUNCH && gap==0 && head!=tail && token[1] && produced==consumed)
                    meta_stalls <= meta_stalls+1'b1;
            end
        end
        if (II2) begin : counters
            // Each LAUNCH clock is exactly one of issue, mandatory gap,
            // missing CSR line, missing token or waiting for metadata.
            // Credit, return and interval counters are overlapping diagnostics.
            wire launch = state==LAUNCH;
            wire eligible = launch && gap==0;
            logic [1:0] issued;
            wire [7:0] count;
            assign count[0] = launch;
            assign count[1] = launch && gap!=0;
            assign count[2] = eligible && !edge_hit;
            assign count[3] = eligible && edge_hit && head==tail;
            assign count[4] = state==DRAIN;
            assign count[5] = decoded && !full && distinct_pair && !read_credit;
            assign count[6] = |pending_reads && !edge_valid;
            assign count[7] = issue && issued[1] && (!PARALLEL || !issued[0]);
            always_ff @(posedge clk) begin
                if (rst || init) adjacent_issues <= 0;
                else if (issue && issued[0]) adjacent_issues <= adjacent_issues+1;
            end
            always_ff @(posedge clk) begin
                issued <= (rst || init) ? 0 : {issued[0],issue};
                for (int i=0;i<8;i++) begin
                    if (rst || init) profile[i] <= 0;
                    else if (count[i]) profile[i] <= profile[i]+1;
                end
            end
        end
    end else if (WIDE) begin : spill
        logic [1:0] inflight;
        logic pending_meta, cached, decoded, sampled;
        logic [15:0] id;
        logic [255:0] line;
        logic [14:0] tag;
        wire local_record = id < 16'd24576;
        wire hit = cached && tag==id[15:1];
        assign record_ready = decoded && (local_record || hit);
        assign meta_req = state==LAUNCH && decoded && !local_record && !hit &&
                          !pending_meta && !inflight && !edge_req && !abort_job;
        // Lines 46080..64511 correspond to reactions 24576..61439.
        assign meta_line = 16'd33792+id[15:1];
        assign spill_data = id[0] ? line[234:128] : line[106:0];
        assign edge_reply = edge_valid && !pending_meta;
        logic [63:0] section;
        logic [1:0] part;
        always_ff @(posedge clk) begin
            section <= edge_buffer[64*pos[3:2] +: 64];
            part <= pos[1:0];
            id <= section[16*part +: 16];
            if (rst || init || abort_job || error) begin
                pending_meta <= 0;
                cached <= 0;
                inflight <= 0;
                sampled <= 0;
                decoded <= 0;
            end else begin
                sampled <= state==LAUNCH && edge_hit && !issue;
                decoded <= sampled && !issue;
                case ({edge_req,edge_reply})
                    2'b10: inflight <= inflight+1'b1;
                    2'b01: inflight <= inflight-1'b1;
                    default: ;
                endcase
                if (meta_req) begin
                    tag <= id[15:1];
                    cached <= 0;
                    pending_meta <= 1;
                end
                if (edge_valid && pending_meta) begin
                    line <= edge_data;
                    cached <= 1;
                    pending_meta <= 0;
                end
            end
        end
    end else begin
        assign edge_reply = edge_valid;
        assign record_ready = 1;
        assign {meta_req,meta_line,spill_data} = 0;
    end
    if (PIPE) begin : prefetch
        // A 32-edge lookahead can touch three 16-edge lines including
        // the one being issued. The fourth bank can fetch the next line.
        // Request only lines intersecting the row, retain until issue.
        localparam integer LB = WINDOW ? 2 : 1;
        logic [255:0] lines [1<<LB];
        logic [(1<<LB)-1:0] reserved,available;
        logic [13:0] next_line,last_line;
        logic [LB-1:0] returning;
        logic active;
        assign edge_req = active && !reserved[next_line[LB-1:0]] && !abort_job && (!PREFETCH || read_credit);
        assign ahead_data = lines[ahead[3+LB:4]];
        assign ahead_valid = available[ahead[3+LB:4]];
        assign edge_line = next_line;
        assign edge_hit = available[pos[3+LB:4]];
        assign pending_edges = reserved!=available;
        assign edge_buffer = lines[pos[3+LB:4]];
        wire [17:0] last_edge = limit-1'b1;
        always_ff @(posedge clk) begin
            if (rst || init || abort_job || error) begin
                active <= 0;
                reserved <= 0;
                available <= 0;
            end else if (start_edges) begin
                next_line <= pos[17:4];
                last_line <= last_edge[17:4];
                returning <= pos[3+LB:4];
                active <= need_edges;
                reserved <= 0;
                available <= 0;
            end else begin
                if (edge_req) begin
                    reserved[next_line[LB-1:0]] <= 1;
                    next_line <= next_line+1'b1;
                    active <= next_line!=last_line;
                end
                if (RAPID && state==WRITE_RANGE && same_upper) active <= 0;
                if (edge_reply && state!=IDLE) begin
                    available[returning] <= 1;
                    lines[returning] <= edge_data;
                    returning <= returning+1'b1;
                end
                if (issue && &pos[3:0]) begin
                    reserved[pos[3+LB:4]] <= 0;
                    available[pos[3+LB:4]] <= 0;
                end
            end
        end
    end else begin : demand
    assign pending_edges = 0;
    logic [13:0] edge_tag;
    logic edge_pending,edge_cached;
    assign edge_line = pos[17:4];
    assign edge_hit = !MIG || (edge_cached && edge_tag==edge_line);
    assign edge_req = MIG && state==LAUNCH && !edge_hit && !edge_pending;
    always_ff @(posedge clk) begin
        if (rst || init || abort_job) begin
            edge_cached <= 0;
            edge_pending <= 0;
        end else if (edge_req) begin
            edge_pending <= 1;
            edge_tag <= edge_line;
            edge_cached <= 0;
        end else if (edge_pending && edge_valid) begin
            edge_pending <= 0;
            edge_cached <= 1;
            edge_buffer <= edge_data;
        end
    end
    end
    localparam int F=A+1;
    logic [4*F-1:0] fields;
    logic [15:0] pending;
    // Skip clean slots without changing the cyclic order of dirty logs.
    wire [15:0] suffix = pending & (16'hffff << log_slot);
    wire [15:0] choices = |suffix ? suffix : pending;
    logic [3:0] next_dirty;
    always_comb begin
        next_dirty = 0;
        for (int k=15;k>=0;k--) if (choices[k]) next_dirty=k[3:0];
    end
    logic [A-7:0] clear_idx;
    (* ram_style="distributed" *) logic [63:0] seen [1<<(A-6)];
    // Invalidate the rows in parallel. The first mark in a row replaces
    // all stale bits, subsequent marks OR into the current barrier's row.
    logic [(1<<(A-6))-1:0] seen_valid;
    logic [23:0] minimum,maximum;
    // Capture the previous envelope during the scan, before WRITE_RANGE.
    // An unchanged upper count leaves all selector masses unchanged. Lower
    // bounds still need updating, since they trigger future repairs.
    if (SPARSE) begin : sparse_repair
        (* ram_style="block" *) logic [23:0] previous [1<<A];
        logic [23:0] scanned;
        always_ff @(posedge clk) begin
            if (range_we) previous[range_addr] <= high;
            if (fetch) scanned <= previous[species];
        end
        assign same_upper = sparse_bounds && scanned==limits[47:24];
    end else assign same_upper = 1'b0;
    logic [24:0] x [2];
    logic [35:0] p [2];
    logic [36:0] q [2];
    logic [48:0] sum [2];
    wire [24:0] hi = {1'b0,maximum} + sum[1][48:27];
    always_ff @(posedge clk) begin
        if (load && bus_addr==22) rows[bus_wdata[A-1:0]] <= data[35:0];
        if (state==CLEAR) seen[clear_idx] <= 0;
        else if (state==TEST) seen[species[A-1:6]] <= marked | (64'd1 << species[5:0]);
        if (state==IDLE) seen_valid <= 0;
        else if (state==TEST) seen_valid[species[A-1:6]] <= 1;
        if (rst || init) begin
            state <= IDLE;
            drain <= 0;
            pauses <= 0;
            scans <= 0;
            updates <= 0;
            cycles <= 0;
        end else if (abort_job || error) state <= IDLE;
        else begin
            if (OVERLAP && drain!=0) drain <= drain-1'b1;
            if (state!=IDLE) cycles <= cycles+1;
            case (state)
                IDLE: if (begin_rowset) begin
                    pauses <= pauses+1;
                    pending <= dirty;
                    log_slot <= cursor;
                    clear_idx <= 0;
                    state <= OVERLAP ? NEXT_SLOT : CLEAR;
                end
                CLEAR: begin
                    clear_idx <= clear_idx+1'b1;
                    if (&clear_idx) state <= NEXT_SLOT;
                end
                NEXT_SLOT: begin
                    fields <= entry;
                    if (!pending) begin
                        resume_after_drain <= 1;
                        state <= OVERLAP && drain!=0 ? DRAIN : RESUME;
                    end
                    else if (pending[log_slot]) state <= FIELD;
                    else if (RAPID) log_slot <= next_dirty;
                    else state <= DROP;
                end
                DROP: begin
                    pending[log_slot] <= 0;
                    log_slot <= log_slot+5'd1==slots ? 0 : log_slot+1'b1;
                    state <= NEXT_SLOT;
                end
                FIELD: begin
                    fields <= fields>>F;
                    if (!(fields[A] || fields[F+A] || fields[2*F+A] || fields[3*F+A])) state <= DROP;
                    else if (fields[A]) begin species <= fields[A-1:0]; state <= MARK; end
                end
                MARK: begin
                    marked <= !OVERLAP || seen_valid[species[A-1:6]] ? seen[species[A-1:6]] : 0;
                    {limit,pos} <= rows[species];
                    state <= TEST;
                end
                TEST: if (marked[species[5:0]]) state <= FIELD;
                      else begin
                          scans <= scans+1;
                          minimum <= '1;
                          maximum <= 0;
                          scan_slot <= 0;
                          state <= SCAN;
                      end
                SCAN, WAIT_SCAN: begin
                    if (fetch) begin
                        scan_slot <= scan_slot+1'b1;
                        if (scan_slot+1'b1==slots) state <= WAIT_SCAN;
                    end
                    if (result) begin
                        if (!done[returned]) begin
                            if (value<minimum) minimum <= value;
                            if (value>maximum) maximum <= value;
                        end
                        if (returned+5'd1==slots) state <= SCALE;
                    end
                end
                // floor(x/10), exact over the 24-bit population range plus 9.
                SCALE: begin
                    x[0] <= {1'b0,minimum};
                    // A one-molecule pad doubles the rate bound at one copy.
                    x[1] <= SPARSE && sparse_bounds && maximum<8 ? 0 : {1'b0,maximum}+25'd9;
                    state <= PRODUCT;
                end
                PRODUCT: begin
                    for (int i=0; i<2; i++) begin
                        p[i] <= x[i][11:0]*24'hcccccd;
                        q[i] <= x[i][24:12]*24'hcccccd;
                    end
                    state <= ADD;
                end
                ADD: begin
                    for (int i=0;i<2;i++) sum[i] <= p[i]+{q[i],12'b0};
                    state <= WIDEN;
                end
                WIDEN: begin
                    limits[23:0] <= minimum-sum[0][48:27];
                    limits[47:24] <= hi[24] ? 24'hffffff : hi[23:0];
                    resume_after_drain <= 0;
                    state <= OVERLAP && drain!=0 ? DRAIN : WRITE_RANGE;
                end
                WRITE_RANGE: begin
                    gap <= PARALLEL ? 0 : 1;
                    if (RAPID && same_upper && pos<limit) state <= DISCARD;
                    else state <= pos==limit || same_upper ? FIELD : LAUNCH;
                end
                DISCARD: if (!pending_edges) state <= FIELD;
                LAUNCH: if (issue) begin
                    updates <= updates+1;
                    pos <= pos+1'b1;
                    // Each reader occurs once in this CSR row.
                    // The next row waits for the pipeline to drain.
                    gap <= PARALLEL ? 0 : II2 ? 1 : BURST ? 2 : 5;
                    // The next scan uses the population port. It cannot
                    // publish new upper bounds, issue or resume before
                    // the last mass/tree patch has cleared the old fence.
                    if (pos+1'b1==limit) begin
                        state <= OVERLAP ? FIELD : DRAIN;
                        drain <= OVERLAP ? 49 : 48;
                    end
                end else if (gap!=0) gap <= gap-1'b1;
                DRAIN: if (!drain) state <= !OVERLAP ? FIELD :
                                              resume_after_drain ? RESUME : WRITE_RANGE;
                       else if (!OVERLAP) drain <= drain-1'b1;
                RESUME: state <= IDLE;
                default: state <= IDLE;
            endcase
        end
    end

    // Bank and pipeline both deep RAMs. Four stages from pos to rx.
    wire [15:0] bank_edge [16];
    logic [15:0] group_edge [4], rx, peek;
    logic [3:0] sel1;
    logic [1:0] sel2;
    if (MIG) begin : external_edges
        for (genvar b=0;b<16;b++) begin : unpack
            logic [15:0] first,held;
            always_ff @(posedge clk) begin
                first <= edge_buffer[16*b +: 16];
                held <= first;
            end
            assign bank_edge[b] = held;
        end
    end else for (genvar b=0;b<16;b++) begin : dep
        (* ram_style="block" *) logic [14:0] ids [8192];
        logic [14:0] first,held;
        always_ff @(posedge clk) begin
            if (load && bus_addr==23 && bus_wdata[16:13]==b)
                ids[bus_wdata[12:0]] <= bus_wdata[31:17];
            first <= ids[pos[12:0]];
            held <= first;
        end
        assign bank_edge[b] = held;
    end
    logic [3:0] sel0;
    always_ff @(posedge clk) begin
        sel0 <= MIG ? pos[3:0] : pos[16:13];
        sel1 <= sel0;
        for (int b=0;b<4;b++) group_edge[b] <= bank_edge[4*b+int'(sel1[1:0])];
        sel2 <= sel1[3:2];
        rx <= group_edge[sel2];
        if (load && bus_addr==25) peek <= bus_wdata[15:0];
    end
    // 4 x (11-bit address, offset, present), coefficient, block/leaf.
    // RAM read during idle serves the v14 cold selector or v13 PS synchronization.
    wire [15:0] lookup = state==IDLE ? (HP ? hp_lookup : peek) : rx;
    logic [15:0] store_rx;
    wire fill = load && bus_addr==24;
    wire [15:0] dest = patch ? store_rx : bus_wdata[15:0];
    localparam int BANKS = WIDE ? 15 : PIPE ? 10 : 8;
    wire [106:0] delayed_meta,inline_meta;
    wire inline_q;
    if (COMPACT) begin : compact_records
        lane_b_inline #(.GUARD(GUARD),.EXT(EXT)) records (.clk,.fill,.map(load && bus_addr==30),
            .issue(issue && use_inline),.value(bus_wdata),.meta(data[106:0]),.index(issue_id),.decoded(inline_meta));
        dly #(.W(1),.N(7)) align (.clk,.d(use_inline),.q(inline_q));
    end else begin
        assign inline_meta = 0;
        assign inline_q = 0;
    end
    dly #(.W(107),.N(7)) meta_pipe (.clk,.d(spill_data),.q(delayed_meta));
    // Interleave consecutive masses across ports. Select the individual
    // repair operand only after the registered bank read.
    localparam int SHIFT = BURST ? 3 : QUAD ? 2 : PAIR ? 1 : 0;
    localparam int WORDS = 1 << SHIFT;
    localparam int TOP = 106 + WORDS*64;
    wire [TOP:0] bank_data [16];
    for (genvar b=BANKS;b<16;b++) assign bank_data[b] = 0;
    for (genvar b=0;b<BANKS;b++) begin : info
        (* ram_style="block" *) logic [106:0] meta [4096];
        logic [106:0] first,held;
        always_ff @(posedge clk) begin
            if ((!WIDE || b<6) && fill && bus_wdata[15:12]==b) meta[bus_wdata[11:0]] <= data[106:0];
            if (!GUARD || (state!=IDLE && lookup[15:12]==b))
                first <= (WIDE && b>=6) ? 107'd0 : meta[lookup[11:0]];
            held <= first;
        end
        assign bank_data[b][106:0] = held;
        for (genvar p=0;p<WORDS;p++) begin : weights
            (* ram_style="block" *) logic [63:0] mass [4096/WORDS];
            logic [63:0] m0,m1;
            always_ff @(posedge clk) begin
                if ((patch || fill || (load && bus_addr==27)) && dest[15:12]==b && ((dest & (WORDS-1))==p))
                    mass[dest[11:SHIFT]] <= patch ? new_mass : data[191:128];
                if (!GUARD || ((state!=IDLE || mass_en) && lookup[15:12]==b))
                    m0 <= mass[lookup[11:SHIFT]];
                m1 <= m0;
            end
            assign bank_data[b][107+p*64 +: 64] = m1;
        end
    end
    logic [3:0] b0;
    (* max_fanout=48 *) logic [3:0] b1;
    logic [1:0] b2;
    logic [TOP:0] half0,half1,half2,half3,record;
    logic use_spill;
    always_ff @(posedge clk) begin
        b0 <= lookup[15:12];
        b1 <= b0;
        b2 <= b1[3:2];
        half0 <= bank_data[{1'b0,b1[1:0]}];
        half1 <= bank_data[{1'b1,b1[1:0]}];
        half2 <= bank_data[{2'b10,b1[1:0]}];
        half3 <= bank_data[{2'b11,b1[1:0]}];
        use_spill <= b1>=6;
        record <= WIDE && (&b2) ? half3 : PIPE && b2[1] ? half2 : b2[0] ? half1 : half0;
        if (WIDE && use_spill) record[106:0] <= inline_q ? inline_meta : delayed_meta;
    end
    assign peek_mass = record[170:107];
    wire [63:0] repair_mass;
    if (BURST) assign peek_upper = record[618:363];
    else assign peek_upper = 0;
    if (!QUAD) assign peek_high = 0;
    if (QUAD) begin : stripe
        wire [SHIFT-1:0] lane;
        dly #(.W(SHIFT),.N(4)) align (.clk,.d(lookup[SHIFT-1:0]),.q(lane));
        assign peek_odd = record[234:171];
        assign peek_high = record[362:235];
        assign repair_mass = record[107+64*lane +: 64];
    end else if (PAIR) begin : parity
        wire odd;
        dly #(.W(1),.N(4)) align (.clk,.d(lookup[0]),.q(odd));
        assign peek_odd = record[234:171];
        assign repair_mass = odd ? peek_odd : peek_mass;
    end else begin
        assign peek_odd = 0;
        assign repair_mass = peek_mass;
    end
    logic [95:0] operands;
    logic [7:0] offsets;
    logic [31:0] coeff;
    for (genvar k=0;k<4;k++) begin : factor
        (* ram_style="block" *) logic [23:0] upper [1<<A];
        logic [23:0] v;
        logic present;
        logic [1:0] dec;
        always_ff @(posedge clk) begin
            if (range_we) upper[range_addr] <= high;
            v <= upper[record[14*k +: A]];
            present <= record[14*k+13];
            // Bit 12 of each extended factor denotes another copy.
            if (EXT) begin
                case (k)
                    0: dec <= 0;
                    1: dec <= {1'b0,record[26]};
                    2: dec <= record[40] ? (record[26] ? 2'd2 : 2'd1) : 0;
                    3: dec <= record[54] ? (record[40] ? (record[26] ? 2'd3 : 2'd2) : 2'd1) : 0;
                endcase
            end else dec <= record[14*k+11 +: 2];
            operands[k*24 +: 24] <= present ? v : 24'd1;
            offsets[k*2 +: 2] <= dec;
        end
    end
    dly #(.W(32),.N(2)) cd (.clk,.d(record[87:56]),.q(coeff));
    logic [9:0] valid;
    always_ff @(posedge clk) valid <= rst || init ? 0 : {valid[8:0],issue};
    wire ready,bad;
    wire [63:0] next_mass,old_mass;
    wire [18:0] index;
    wire [15:0] reaction;
    // Count every completed propensity and every changed mass by block.
    // Forward consecutive updates to the same LUTRAM address.
    if (OVERLAP) begin : per_block
        (* ram_style="distributed" *) logic [63:0] counters [128];
        logic [127:0] populated;
        logic [6:0] rd, wr;
        logic sample, commit, different, increment;
        logic [63:0] prior_counts;
        wire [63:0] revised_counts =
            {prior_counts[63:32]+{31'd0,increment},prior_counts[31:0]+32'd1};
        always_ff @(posedge clk) begin
            sample <= ready;
            rd <= index[18:12];
            different <= next_mass!=old_mass;
            wr <= rd;
            increment <= different;
            prior_counts <= populated[rd] ? counters[rd] : 0;
            commit <= sample;
            if (commit) begin
                counters[wr] <= revised_counts;
                if (PARALLEL && rd==wr) prior_counts <= revised_counts;
                populated[wr] <= 1;
            end
            if (rst || init) begin
                populated <= 0;
                sample <= 0;
                commit <= 0;
            end
        end
        assign block_profile = populated[profile_addr[6:0]] ?
            counters[profile_addr[6:0]][32*profile_addr[7] +: 32] : 0;
    end else assign block_profile = 0;
    if (PARALLEL) begin : dual
        // Each CSR row contains distinct reactions. Alternate the two
        // pipelines and keep completions in edge order, including zeros.
        // A zero product has no rounding or overflow error. A nonzero
        // product rounded to zero must still go through the range check.
        wire [3:0] empty;
        for (genvar k=0;k<4;k++)
            assign empty[k] = operands[24*k +: 24] <= {22'd0,offsets[2*k +: 2]};
        wire bypass = valid[9] && (coeff[23:0]==0 || |empty);
        logic turn;
        logic [25:0] zeros; // one input register plus 25 cycles in lane_b_rate
        wire [1:0] complete,failed;
        wire [63:0] mass [2];
        for (genvar i=0;i<2;i++) begin : units
            logic [95:0] counts;
            logic [7:0] dec;
            logic [31:0] c;
            logic launch;
            always_ff @(posedge clk) begin
                launch <= !rst && !init && valid[9] && !bypass && turn==i;
                if (valid[9] && !bypass && turn==i) begin
                    counts <= operands;
                    dec <= offsets;
                    c <= coeff;
                end
            end
            lane_b_rate rate (.clk,.reset(rst || init),.valid(launch),.counts,.offsets(dec),
                .mantissa(c[23:0]),.rate_shift(c[31:24]),.out_valid(complete[i]),
                .rate(mass[i]),.range_error(failed[i]));
        end
        logic [63:0] result_mass;
        logic done_q,failed_q,zero_q;
        always_ff @(posedge clk) begin
            zeros <= {zeros[24:0],bypass};
            done_q <= |complete || zeros[25];
            failed_q <= |(complete & failed);
            zero_q <= zeros[25];
            result_mass <= zeros[25] ? 0 : complete[0] ? mass[0] : mass[1];
            if (valid[9] && !bypass) turn <= !turn;
            if (bypass) zero_bypasses <= zero_bypasses+1;
            if (zero_q && old_mass!=0) zero_patches <= zero_patches+1;
            if (rst || init) begin
                turn <= 0;
                zeros <= 0;
                done_q <= 0;
                zero_q <= 0;
                zero_bypasses <= 0;
                zero_patches <= 0;
            end
        end
        assign ready = done_q;
        assign bad = failed_q;
        assign next_mass = result_mass;
    end else begin : single_rate
        lane_b_rate rate (.clk,.reset(rst),.valid(valid[9]),.counts(operands),.offsets,
            .mantissa(coeff[23:0]),.rate_shift(coeff[31:24]),.out_valid(ready),
            .rate(next_mass),.range_error(bad));
        assign zero_bypasses = 0;
        assign zero_patches = 0;
    end
    dly #(.W(83),.N(PARALLEL ? 29 : 27)) md (.clk,.d({repair_mass,record[106:88]}),.q({old_mass,index}));
    dly #(.W(16),.N(PARALLEL ? 33 : 31)) jd (.clk,.d(rx),.q(reaction));
    logic changed,apply_update;
    logic [63:0] removed,added,diff;
    logic [18:0] location, pending_leaf;
    logic [15:0] pending_rx;
    logic [63:0] pending_delta;
    wire [6:0] stale_block = PARALLEL ? pending_leaf[18:12] : leaf[18:12];
    logic [15:0] address;
    logic [64:0] revised;
    // A patch commits to the global total three clocks after ready.
    // Delay the arithmetic check until any prior patch is visible
    // (one extra clock for interval three, two for interval two).
    // Check each ordered transition at commit, when the previous
    // patch (even one clock earlier) is visible in the global total.
    wire [63:0] prior_at_patch;
    dly #(.W(64),.N(3)) before_patch (.clk,.d(old_mass),.q(prior_at_patch));
    logic [63:0] before_total,before_mass;
    logic check_patch,increase;
    always_ff @(posedge clk) begin
        check_patch <= !rst && !init && patch;
        before_total <= total;
        before_mass <= prior_at_patch;
        increase <= new_mass > prior_at_patch;
    end
    wire transition_error = check_patch && (before_mass > before_total ||
        (increase ? total < before_total : total > before_total));
    logic ready_qq, sum_qq;
    logic [63:0] old_qq,new_qq;
    logic check_ready, check_update, check_sum;
    logic [63:0] check_old, check_new;
    wire [63:0] prior = II2 ? old_qq : BURST ? check_old : old_mass;
    always_ff @(posedge clk) begin
        changed <= ready && next_mass!=old_mass;
        check_ready <= !rst && !init && ready;
        check_update <= !rst && !init && changed;
        check_sum <= !rst && !init && check_update;
        ready_qq <= !rst && !init && check_ready;
        sum_qq <= !rst && !init && check_sum;
        old_qq <= check_old;
        new_qq <= check_new;
        check_old <= old_mass;
        check_new <= next_mass;
        removed <= total-prior;
        added <= II2 ? new_qq : BURST ? check_new : next_mass;
        diff <= next_mass-old_mass;
        location <= index;
        address <= reaction;
        apply_update <= changed;
        revised <= {1'b0,removed}+added;
        // With consecutive changes, hold the payload until the exact
        // same cycle as patch. The old two-cycle version held it implicitly.
        pending_leaf <= location;
        pending_rx <= address;
        pending_delta <= diff;
        if (PARALLEL && apply_update) begin
            leaf <= pending_leaf;
            store_rx <= pending_rx;
            new_mass <= new_qq;
            delta <= pending_delta;
        end else if (!PARALLEL && changed) begin
            leaf <= location;
            store_rx <= address;
            new_mass <= BURST ? check_new : added;
            delta <= diff;
        end
        patch <= apply_update;
        if (rst || init) begin
            patch <= 0;
            changed <= 0;
            apply_update <= 0;
            patches <= 0;
            stale <= 0;
            error <= 0;
        end else begin
            if (load && bus_addr==26) stale[bus_wdata[6:0]] <= 0;
            if (apply_update) begin
                patches <= patches+1;
                stale[stale_block] <= 1;
            end
            if ((ready && bad) || (PARALLEL ? transition_error :
                (((II2 ? ready_qq : BURST ? check_ready : ready) && prior>total)
                || ((II2 ? sum_qq : BURST ? check_sum : apply_update) && revised[64])))
                || (state==SCALE && minimum>maximum)) error <= 1;
        end
    end
endmodule

// 36,864 compact records beyond the six BRAM metadata banks. The rate
// occupies 36 RAMB36s. A distributed 31-bit field carries order, two
// species and block. Register every level of the mux tree. Neither mass
// writes nor the idle cold reader address this storage.
module lane_b_inline #(parameter bit GUARD=0, EXT=0, localparam int A=EXT ? 12 : 11) (
    input wire clk, fill, map, issue,
    input wire [31:0] value,
    input wire [106:0] meta,
    input wire [15:0] index,
    output wire [106:0] decoded
);
    localparam int P=2*A+9, WIDTH=P+32;
    logic [11:0] base [128];
    logic [15:0] ix;
    logic wr,read_bank;
    logic [WIDTH-1:0] packed_q;
    logic [1:0] order;
    always_comb order = meta[41] ? 3 : meta[27] ? 2 : meta[13] ? 1 : 0;
    always_ff @(posedge clk) begin
        if (map) base[value[22:16]] <= value[11:0];
        wr <= fill && value[15:0]>=24576;
        read_bank <= issue;
        if (fill) begin
            ix <= value[15:0];
            packed_q <= {meta[87:56],meta[106:100],order,meta[14 +: A],meta[A-1:0]};
        end else if (issue) ix <= index;
    end
    // t0 captures the ID on the issue edge. Hold inactive addresses
    // stable. t1 distributes the single-port address to the 1K banks.
    wire [WIDTH-1:0] word [36];
    logic [15:0] r1,r2,r3,r4,r5,r6;
    always_ff @(posedge clk) begin
        r1 <= ix; r2 <= r1; r3 <= r2; r4 <= r3; r5 <= r4; r6 <= r5;
    end
    for (genvar b=0;b<36;b++) begin : banks
        localparam int W=EXT ? WIDTH : P;
        logic [9:0] addr;
        logic [WIDTH-1:0] wdata;
        logic we,read_enable;
        logic [W-1:0] parts [4],fields;
        always_ff @(posedge clk) begin
            we <= wr && ix[15:10]==24+b;
            read_enable <= read_bank && ix[15:10]==24+b;
            if (ix[15:10]==24+b) addr <= ix[9:0];
            if (wr && ix[15:10]==24+b) wdata <= packed_q;
            fields <= parts[r2[9:8]];
        end
        for (genvar a=0;a<4;a++) begin : banks256
            (* ram_style="distributed" *) logic [W-1:0] ram [256];
            always_ff @(posedge clk) begin
                if (we && addr[9:8]==a) ram[addr[7:0]] <= wdata[W-1:0];
                if (!GUARD || read_enable) parts[a] <= ram[addr[7:0]];
            end
        end
        // Free the coefficient BRAMs for 16 x 4096 populations.
        if (EXT) assign word[b] = fields;
        else begin : separate_rate
            (* ram_style="block" *) logic [31:0] coeff [1024];
            logic [31:0] c0,c1;
            always_ff @(posedge clk) begin
                if (we) coeff[addr] <= wdata[62:31];
                if (!GUARD || read_enable) c0 <= coeff[addr];
                c1 <= c0;
            end
            assign word[b] = {c1,fields};
        end
    end
    logic [WIDTH-1:0] bank [9], chunk [3], compact;
    // Group the nine 4K banks by the low two bits of the 4K bank ID.
    always_ff @(posedge clk) begin
        for (int b=0;b<9;b++) bank[b] <= word[4*b+int'(r3[11:10])];
        chunk[0] <= r4[12] ? bank[1] : bank[0];
        chunk[1] <= bank[2+int'(r4[13:12])];
        chunk[2] <= bank[6+int'(r4[13:12])];
        case (r5[15:14])
            1: compact <= chunk[0];
            2: compact <= chunk[1];
            default: compact <= chunk[2];
        endcase
    end
    wire [6:0] block_id = compact[P-1 -: 7];
    wire [11:0] offset = r6[11:0] - base[block_id];
    wire [A-1:0] a = compact[A-1:0], b = compact[A +: A];
    wire [13:0] f0 = |compact[2*A +: 2] ? {1'b1,{(13-A){1'b0}},a} : 0;
    wire [13:0] f1 = compact[2*A+1] ? {1'b1,{(12-A){1'b0}},a==b,b} : 0;
    assign decoded = {block_id,offset,compact[P +: 32],28'b0,f1,f0};
endmodule
`default_nettype wire
