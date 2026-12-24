// Design B single-lane experiment. GP0 word map in docs/w7_design_b.md.
// 64 consecutive issue positions per 80 clocks. A bound exit stops
// issue exactly at that slot's next turn. Drain before ARM updates.
`default_nettype none
module lane_b #(parameter logic [31:0] IMAGE_ID = 32'h55B30101,
                parameter bit SHARED = 0, PIPE_RAM = 0) (
    input wire clk, rst, bus_we, bus_re,
    input wire [11:0] bus_addr,
    input wire [31:0] bus_wdata,
    output logic [31:0] bus_rdata,
    output logic bus_rvalid,
    // Paired lanes share only model constants. Read latency to the
    // consumer registers must stay at two clocks on both paths.
    output wire [13:0] edge_read,
    output wire [11:0] desc_read,
    input wire [11:0] shared_edge_q,
    input wire [119:0] shared_desc_q,
    output wire edge_load, desc_load,
    output wire [119:0] desc_data
);
    import ssa_fn::*;
    import lane_model_pkg::*;
    localparam int PERIOD=80, TREE=14, META=TREE+24+2, READ=META+(PIPE_RAM ? 7 : 5),
                   RATE=READ+1+25, WB=RATE+1;
    logic running, fault;
    logic [6:0] phase, drain;
    logic [63:0] done, total, horizon, dirty;
    logic [6:0] scale;
    logic [31:0] cycles, events, proposals;
    logic [127:0] data;
    logic [8:0] species;
    wire busy = running || drain != 0;
    logic scanning;
    logic repairing;
    localparam bit AUTO_SERVICE = IMAGE_ID == 32'h55B60501;
    wire owned, local_scan, local_repair, local_range, local_resume, local_fault;
    wire [8:0] local_species;
    wire [29:0] local_edges;
    wire [47:0] local_limits;
    wire [31:0] pauses, scans, updates, scan_cycles, repair_cycles;
    wire load = bus_we && !busy && !scanning && !repairing && !owned;
    wire repair = (load && bus_addr == 12) || local_repair;
    wire set_edge = load && bus_addr == 13;
    wire resume_job = (load && bus_addr == 14) || local_resume;
    wire scan = (load && bus_addr == 10) || local_scan;
    wire start = load && bus_addr == 1;
    wire init = load && bus_addr == 2;
    wire seed = load && bus_addr == 3;
    wire set_x = load && bus_addr == 4;
    wire set_range = load && bus_addr == 5;
    wire set_rx = load && bus_addr == 6;
    wire set_mass = load && bus_addr == 7;
    wire set_node = load && bus_addr == 8;
    always_ff @(posedge clk) if (local_scan) species <= local_species;
    else if (load) begin
        if (bus_addr[11:2] == 4) data[bus_addr[1:0]*32 +: 32] <= bus_wdata;
        if (bus_addr == 9 || scan) species <= bus_wdata[8:0];
        if (init) begin
            horizon <= data[63:0];
            scale <= bus_wdata[6:0]; // ft + frac
        end
    end

    logic [PERIOD-1:0] valid, escaped;
    wire stop = escaped[PERIOD-1] || &done || fault;
    wire [5:0] slot = phase[5:0];
    wire issue = running && !stop && !phase[6] && !done[slot];
    wire [5:0] tag [PERIOD+1];
    assign tag[0] = slot;
    for (genvar j=1; j<=PERIOD; j++) begin : tags
        dly #(.W(6)) t (.clk, .d(tag[j-1]), .q(tag[j]));
    end
    always_ff @(posedge clk) begin
        if (rst || init) begin
            running <= 0;
            drain <= 0;
            phase <= 0;
            cycles <= 0;
            valid <= 0;
        end else begin
            valid <= {valid[PERIOD-2:0],issue};
            if (busy) cycles <= cycles+1;
            if (start || resume_job) running <= 1;
            if (running && stop) begin
                running <= 0;
                drain <= PERIOD;
            end else if (running) phase <= phase == PERIOD-1 ? 0 : phase+1'b1;
            else if (drain != 0) drain <= drain-1'b1;
        end
    end

    wire [63:0] r3;
    wire terminal;
    wire signed [129:0] target;
    lane_b_draw draw (.issuing(1'b0), .retire(1'b0), .retire_slot(6'b0), .clk, .rst, .init, .seed, .seed_slot(bus_wdata[5:0]), .slot,
        .data, .total, .horizon, .scale, .valid(valid[29:0]), .t4(tag[4]), .t27(tag[27]), .t29(tag[29]), .t30(tag[30]),
        .done, .r3, .terminal, .target);
    wire [11:0] reaction;
    // The ARM supplies one [begin,end) dependency range per changed
    // species. Reuse the idle descriptor, rate and selector pipelines.
    // Each reaction appears once per species, so the mass reads in a
    // range never depend on a preceding write in the same range.
    localparam int LOOKUP=2, TO_META=2+READ-META, TO_RATE=TO_META+1+25;
    assign edge_load = set_edge;
    assign desc_load = set_rx;
    assign desc_data = data[119:0];
    logic [14:0] edge_ptr, edge_end;
    logic [2:0] gap;
    logic [11:0] edge_q, repair_rx;
    wire launch = repairing && edge_ptr < edge_end && gap == 0;
    logic [LOOKUP+TO_RATE+5:0] pending;
    assign edge_read = edge_ptr[13:0];
    if (!SHARED) begin : g_edges
        logic [11:0] edges [16384];
        always_ff @(posedge clk) begin
            if (set_edge) edges[bus_wdata[13:0]] <= bus_wdata[25:14];
            edge_q <= edges[edge_read];
        end
    end
    always_ff @(posedge clk) begin
        repair_rx <= SHARED ? shared_edge_q : edge_q;
        if (rst || init) begin
            repairing <= 0;
            pending <= '0;
        end else if (repair) begin
            edge_ptr <= local_repair ? local_edges[14:0] : bus_wdata[14:0];
            edge_end <= local_repair ? local_edges[29:15] : bus_wdata[29:15];
            gap <= 0;
            repairing <= 1;
        end else if (repairing) begin
            pending <= {pending[LOOKUP+TO_RATE+4:0],launch};
            if (launch) begin
                edge_ptr <= edge_ptr + 1'b1;
                gap <= 5; // six clocks between changes to a common ancestor
            end else if (gap != 0) gap <= gap - 1'b1;
            if (edge_ptr >= edge_end && !(|pending)) repairing <= 0;
        end
    end
    wire [11:0] lookup = repairing ? repair_rx : reaction;
    wire [11:0] repair_leaf;
    wire [63:0] prior;
    logic [63:0] mass_q, mass;
    dly #(.W(12),.N(TO_RATE)) dj (.clk, .d(repair_rx), .q(repair_leaf));
    dly #(.W(64),.N(TO_RATE-2)) dm (.clk, .d(mass), .q(prior));
    wire apply_rate = pending[LOOKUP+TO_RATE-1];
    logic patch, adjust_total;
    logic [11:0] leaf;
    logic [63:0] delta, replacement;
    logic [64:0] remainder, new_total;
    wire tree_ready;
    lane_b_select sel (.clk, .reset(rst), .wr_valid(set_node), .wr_ready(tree_ready),
        .wr_node(bus_wdata[11:0]), .wr_left(data[63:0]), .valid(valid[TREE-1]), .ready(),
        .target(target[127:64]), .patch, .leaf, .delta, .out_valid(), .reaction);
    assign desc_read = lookup;
    // One physical write port shared between GP0 and the drained repair
    // pipeline. Do not infer two writers plus an independent read port.
    wire mass_we = set_mass || patch;
    wire [11:0] mass_addr = patch ? leaf : bus_wdata[11:0];
    wire [63:0] mass_data = patch ? replacement : data[63:0];
    (* ram_style="block" *) logic [63:0] masses [4096];
    logic [119:0] desc_q, desc;
    if (!SHARED) begin : g_descriptors
        (* ram_style="block" *) logic [119:0] descriptors [4096];
        always_ff @(posedge clk) begin
            if (set_rx) descriptors[bus_wdata[11:0]] <= data[119:0];
            desc_q <= descriptors[lookup];
        end
    end
    always_ff @(posedge clk) begin
        if (mass_we) masses[mass_addr] <= mass_data;
        desc <= SHARED ? shared_desc_q : desc_q;
        mass_q <= masses[lookup];
        mass <= mass_q;
    end
    wire [63:0] uniform3, test;
    wire signed [129:0] threshold;
    dly #(.W(64),.N(META-5)) dr (.clk, .d(r3), .q(uniform3));
    mulp #(.A(65),.B(65),.STAGES(10)) accept_mul (.clk, .a({1'b0,uniform3}), .b({1'b0,mass}), .p(threshold));
    dly #(.W(64),.N(RATE-META-10)) da (.clk, .d(threshold[127:64]), .q(test));

    wire [95:0] counts, updated;
    wire [35:0] addresses;
    wire [3:0] mask, outside, overflow;
    wire rd_ready, wr_ready, result;
    logic commit;
    // Reuse the pipelined read port after drain. The completion tag
    // excludes finished slots and includes the last returned count.
    logic [6:0] cursor;
    logic [23:0] minimum, maximum;
    wire [5:0] returned;
    wire fetch = scanning && !cursor[6];
    wire peek = bus_re && bus_addr[11:6] == 1 && !busy && !scanning;
    always_ff @(posedge clk) begin
        if (rst) scanning <= 0;
        else if (scan) begin
            scanning <= 1;
            cursor <= 0;
            minimum <= '1;
            maximum <= 0;
        end else if (scanning) begin
            if (fetch && rd_ready) cursor <= cursor + 1'b1;
            if (result) begin
                if (!done[returned]) begin
                    if (counts[23:0] < minimum) minimum <= counts[23:0];
                    if (counts[23:0] > maximum) maximum <= counts[23:0];
                end
                if (&returned) scanning <= 0;
            end
        end
    end
    lane_b_counts #(.PIPE_RAM(PIPE_RAM)) bank (.clk, .reset(rst),
        .rd_valid(valid[META-1] || peek || fetch), .rd_ready,
        .rd_slot(scanning ? cursor[5:0] : peek ? bus_addr[5:0] : tag[META]),
        .rd_len((peek || scanning) ? 3'd1 : 3'd4),
        .rd_addr((peek || scanning) ? {27'd0,species} : desc[35:0]),
        .out_valid(result), .counts, .out_slot(returned),
        .wr_valid(commit || set_x), .wr_ready,
        .wr_slot(set_x ? bus_wdata[14:9] : tag[WB]), .wr_len(set_x ? 3'd1 : 3'd4),
        .wr_addr(set_x ? {27'd0,bus_wdata[8:0]} : addresses),
        .wr_data(set_x ? {72'd0,data[23:0]} : updated), .wr_mask(set_x ? 4'd1 : mask));

    wire [119:0] meta;
    dly #(.W(120),.N(READ-META)) dmeta (.clk, .d(desc), .q(meta));
    // The descriptor is available before meta. Read the
    // same four interval memories early for the upper propensity.
    logic [95:0] upper_q;
    wire [95:0] upper;
    dly #(.W(96),.N(READ-META-1)) du (.clk, .d(upper_q), .q(upper));
    wire [95:0] population = repairing ? upper : counts;
    logic [95:0] factors;
    logic [39:0] coeff;
    always_ff @(posedge clk) begin
        coeff <= meta[119:80];
        for (int i=0; i<4; i++) begin
            factors[i*24 +: 24] <= meta[70+i*3] ? 24'd1 : population[24*meta[68+i*3 +: 2] +: 24];
        end
    end
    wire [63:0] actual;
    wire rate_bad, finished;
    lane_b_rate evaluate (.clk, .reset(rst), .valid(valid[READ]),
        .counts(factors), .offsets(coeff[7:0]), .mantissa(coeff[31:8]), .rate_shift(coeff[39:32]),
        .out_valid(), .rate(actual), .range_error(rate_bad));
    dly #(.N(RATE-30)) dh (.clk, .d(terminal), .q(finished));
    wire candidate = valid[RATE-1] && !finished;
    always_ff @(posedge clk) begin
        commit <= !rst && candidate && test < actual;
        if (rst || init) begin
            events <= 0;
            proposals <= 0;
        end else begin
            if (candidate) proposals <= proposals+1;
            if (commit) events <= events+1;
        end
    end

    // Check only changed species. Keep copies of the interval RAM for
    // four independent reads. Log one packed exit record per dirty slot.
    // One update changes the leaf, all twelve levels and the total.
    // Keep the subtract and add on separate clocks for full-width rates.
    logic sum_error;
    always_ff @(posedge clk) begin
        patch <= !rst && apply_rate && actual != prior;
        leaf <= repair_leaf;
        delta <= actual - prior;
        replacement <= actual;
        remainder <= {1'b0,total} - {1'b0,prior};
        adjust_total <= !rst && patch;
        new_total <= remainder + {1'b0,replacement};
        sum_error <= remainder[64];
        if (start) total <= data[63:0];
        else if (adjust_total) total <= new_total[63:0];
    end

    logic [47:0] bounds [512];
    wire [8:0] range_addr = local_range ? local_species : bus_wdata[8:0];
    wire [47:0] range_data = local_range ? local_limits : data[47:0];
    always_ff @(posedge clk) if (set_range || local_range) bounds[range_addr] <= range_data;
    wire [39:0] record;
    for (genvar i=0; i<4; i++) begin : changes
        wire [8:0] addr = meta[9*i +: 9];
        wire [7:0] delta = meta[36+8*i +: 8];
        logic [24:0] value;
        logic [47:0] limits;
        logic changed, over, out_of_range;
        always_ff @(posedge clk) begin
            value <= {1'b0,counts[24*i +: 24]} + {{17{delta[7]}},delta};
            limits <= bounds[addr];
            upper_q[24*i +: 24] <= bounds[desc[9*i +: 9]][47:24];
            changed <= |delta;
            over <= changed && value[24];
            out_of_range <= changed && (value[23:0] < limits[23:0] || value[23:0] > limits[47:24]);
        end
        dly #(.W(9),.N(WB-READ)) di (.clk, .d(addr), .q(addresses[9*i +: 9]));
        dly #(.W(25),.N(WB-READ-1)) dv (.clk, .d({changed,value[23:0]}), .q({mask[i],updated[24*i +: 24]}));
        dly #(.W(2),.N(WB-READ-2)) de (.clk, .d({over,out_of_range}), .q({overflow[i],outside[i]}));
        assign record[10*i +: 10] = {outside[i],addresses[9*i +: 9]};
    end
    logic [39:0] log_mem [64];
    if (AUTO_SERVICE) begin : g_service
        wire [5:0] log_slot;
        lane_b_service controller (.clk, .rst, .init, .start, .enable(bus_wdata[8]),
            .busy, .finished(&done), .fault, .scanning, .repairing,
            .row_we(load && bus_addr == 15), .row_index(bus_wdata[8:0]), .row_data(data[29:0]),
            .dirty, .slot(log_slot), .entry(log_mem[log_slot]), .minimum, .maximum,
            .owned, .scan(local_scan), .set_bounds(local_range), .repair(local_repair),
            .restart(local_resume), .species(local_species), .edges(local_edges),
            .limits(local_limits), .pauses, .scans, .updates, .scan_cycles, .repair_cycles,
            .error(local_fault));
    end else begin
        assign {owned,local_scan,local_repair,local_range,local_resume,local_fault} = '0;
        assign {local_species,local_edges,local_limits} = '0;
        assign {pauses,scans,updates,scan_cycles,repair_cycles} = '0;
    end
    always_ff @(posedge clk) begin
        if (rst || start || resume_job || init) begin
            dirty <= 0;
            escaped <= 0;
        end else begin
            escaped <= {escaped[PERIOD-2:0],1'b0};
            escaped[WB] <= commit && |outside;
            if (commit && |outside) begin
                dirty[tag[WB]] <= 1;
                log_mem[tag[WB]] <= record;
            end
        end
        if (rst || init) fault <= 0;
        else if ((valid[META-1] && !rd_ready) || (set_node && !tree_ready) ||
                 (apply_rate && rate_bad) || (adjust_total && (sum_error || new_total[64])) ||
                 (candidate && rate_bad) || (commit && (|overflow || !wr_ready))) fault <= 1;
    end

    // Count reads use the same bank path while stopped.
    always_ff @(posedge clk) begin
        bus_rvalid <= bus_re && !peek;
        case (bus_addr)
            0: bus_rdata <= IMAGE_ID;
            1: bus_rdata <= {27'd0,repairing,scanning,fault || local_fault,&done,busy || owned};
            2: bus_rdata <= cycles;
            3: bus_rdata <= proposals;
            4: bus_rdata <= events;
            5: bus_rdata <= dirty[31:0];
            6: bus_rdata <= dirty[63:32];
            7: bus_rdata <= done[31:0];
            8: bus_rdata <= done[63:32];
            10: bus_rdata <= {8'd0,minimum};
            11: bus_rdata <= {8'd0,maximum};
            12: bus_rdata <= total[31:0];
            13: bus_rdata <= total[63:32];
            20: bus_rdata <= pauses;
            21: bus_rdata <= scans;
            22: bus_rdata <= updates;
            23: bus_rdata <= scan_cycles;
            24: bus_rdata <= repair_cycles;
            default: bus_rdata <= bus_addr[6] ? 32'(log_mem[bus_addr[5:0]][39:32])
                                             : log_mem[bus_addr[5:0]][31:0];
        endcase
        if (result && !busy && !scanning) begin
            bus_rvalid <= 1;
            bus_rdata <= {8'd0,counts[23:0]};
        end
        if (rst) bus_rvalid <= 0;
    end
endmodule
// Common W7 proposal pipeline. From issue, selection target at 14,
// third draw at 5, terminal decision at 30. Keep total fixed through drain.
module lane_b_draw #(parameter int RETIRE=0, parameter bit FORWARD=0) (
    input wire issuing,
    input wire retire,
    input wire [5:0] retire_slot,
    input wire clk, rst, init, seed,
    input wire [5:0] seed_slot, slot,
    input wire [127:0] data,
    input wire [63:0] total, horizon,
    input wire [6:0] scale,
    input wire [29:0] valid,
    input wire [5:0] t4, t27, t29, t30,
    output wire [63:0] arrival,
    output logic [63:0] done, r3,
    output logic terminal,
    output wire signed [129:0] target
);
    import ssa_fn::*;
    import lane_model_pkg::*;
    // Three draws from one stream, consumed speculatively on terminal turns.
    // Keep the small per-slot stores in LUTRAM. In the paired array
    // automatic BRAM inference corrupted slot zero on the board.
    (* ram_style="distributed" *) logic [127:0] streams [64];
    logic [127:0] rng1, rng2, rng3, rng4;
    logic [63:0] a, b, c, r1, r2;
    // The next visit can precede architectural retirement. Forward only
    // within this issue burst. On any drain the committed store becomes
    // authoritative again, including for a blocked slot and younger turns.
    if (FORWARD) begin : speculative_rng
        (* ram_style="distributed" *) logic [127:0] ahead [16];
        logic [15:0] pending;
        always_ff @(posedge clk) begin
            if (!issuing || rst || init) pending <= 0;
            else if (valid[3]) begin
                ahead[t4[3:0]] <= rng4;
                pending[t4[3:0]] <= 1;
            end
            rng1 <= pending[slot[3:0]] ? ahead[slot[3:0]] : streams[slot];
        end
    end else begin : committed_rng
        always_ff @(posedge clk) rng1 <= streams[slot];
    end
    always_ff @(posedge clk) begin
        rng2 <= xoro_next_state(rng1);
        rng3 <= xoro_next_state(rng2);
        rng4 <= xoro_next_state(rng3);

        a <= rng1[63:0]*5;
        b <= rng2[63:0]*5;
        c <= rng3[63:0]*5;
        r1 <= {a[56:0],a[63:57]}*9;
        r2 <= {b[56:0],b[63:57]}*9;
        r3 <= {c[56:0],c[63:57]}*9;
    end

    // ---- -ln u (NegLog): U = (r1 >> 11) + 1 in [1, 2^53] -------------------------------------
    logic [53:0] U4, U5;
    logic [6:0]  bl5;
    logic [52:0] X6;
    logic [5:0]  z1_6;
    logic        max6;
    always_ff @(posedge clk) begin
        U4 <= {1'b0, r1[63:11]} + 1;
        U5 <= U4;
        bl5 <= 7'(bitlen64(64'(U4)));
        z1_6 <= 6'(54 - bl5);                  // z1 = 53 - n + 1
        X6 <= 53'(U5 << (54 - bl5));           // (U << z1) - 2^53
        max6 <= U5[53];
    end
    logic [47:0] nlp;
    segpoly #(.SEL(0), .OW(48)) u_ln1p (.clk(clk), .X(64'(X6)), .y(nlp));
    logic [5:0] z1_d; logic max_d;
    dly #(.W(7), .N(10)) d_z1 (.clk(clk), .d({max6, z1_6}), .q({max_d, z1_d}));
    // L = z1 ln2 - poly, over two stages (the constant multiply, then the subtract): L is needed
    // only at the waiting-time product, long after the selection path sets the pace
    logic [47:0] zl, nlp_r, Lval; logic max_r;
    always_ff @(posedge clk) begin
        zl <= 48'(z1_d * LN2);
        nlp_r <= nlp;
        max_r <= max_d;
        Lval <= max_r ? 48'd0 : zl - nlp_r;
    end
    logic [23:0] Lm; logic [6:0] sL;
    round_sig24 #(.IW(48)) u_rl (.clk(clk), .v(Lval), .m(Lm), .s(sL));


    // Reciprocal is invariant for the whole burst and settles before Lm (21).
    logic [6:0] nb;
    logic [62:0] norm;
    logic signed [9:0] shift;
    always_ff @(posedge clk) begin
        nb <= 7'(bitlen64(total));
        norm <= 63'(total << (64-nb));
        shift <= 10'(scale) - 10'd73 - 10'(nb);
    end
    wire [34:0] recip;
    wire [23:0] rm;
    wire [6:0] sr;
    segpoly #(.SEL(1),.OW(35)) inv (.clk, .X({1'b0,norm}), .y(recip));
    round_sig24 #(.IW(35)) rr (.clk, .v(recip), .m(rm), .s(sr));
    wire signed [49:0] prod;
    mulp #(.A(25),.B(25),.STAGES(4)) time_mul (.clk, .a({1'b0,Lm}), .b({1'b0,rm}), .p(prod));
    // Align a 48-bit product with an extra low rounding bit, saturating
    // on overflow. shift+sL+sr is at most 79 for the supported scales.
    wire [7:0] distance;
    dly #(.W(8),.N(4)) dx (.clk, .d(8'd79-shift[7:0]-sL-sr), .q(distance));
    logic [127:0] coarse, aligned;
    logic [3:0] fine;
    logic [64:0] dt;
    (* ram_style="distributed" *) logic [63:0] times [64];
    logic [63:0] now;
    logic [65:0] future;

    always_ff @(posedge clk) begin
        coarse <= {prod[47:0],80'b0} >> {distance[7:4],4'b0}; // 26
        fine <= distance[3:0];
        aligned <= coarse >> fine;
        dt <= |aligned[127:65] ? '1 : {1'b0,aligned[64:1]} + 65'(aligned[0]);
        now <= times[t27];
        future <= 66'(now) + 66'(dt);
        terminal <= !total || future >= 66'(horizon); // 30
    end
    // v17 evaluates the next draw speculatively. Delay all three
    // architectural writes until the preceding proposal has committed.
    if (RETIRE != 0) begin : late_draw
        wire [127:0] stream_next;
        wire [63:0] time_next;
        assign arrival = time_next;
        wire finished;
        dly #(.W(128),.N(RETIRE-4)) ds (.clk,.d(rng4),.q(stream_next));
        dly #(.W(64),.N(RETIRE-29)) dt_next (.clk,.d(future[63:0]),.q(time_next));
        dly #(.W(1),.N(RETIRE-30)) df (.clk,.d(terminal),.q(finished));
        always_ff @(posedge clk) begin
            if (seed) begin streams[seed_slot] <= data; times[seed_slot] <= 0; end
            else if (retire) begin
                streams[retire_slot] <= stream_next;
                times[retire_slot] <= time_next;
            end
            if (rst || init) done <= 0;
            else if (retire && finished) done[retire_slot] <= 1;
        end
    end else begin : early_draw
      assign arrival = future[63:0];
      always_ff @(posedge clk) begin
        if (seed) streams[seed_slot] <= data;
        else if (valid[3]) streams[t4] <= rng4;
        if (seed) times[seed_slot] <= 0;
        else if (valid[28]) times[t29] <= future[63:0];
        if (rst || init) done <= 0;
        else if (valid[29] && terminal) done[t30] <= 1;
      end
    end


    mulp #(.A(65),.B(65),.STAGES(10)) choose (.clk, .a({1'b0,r2}), .b({1'b0,total}), .p(target));
endmodule
`default_nettype wire
