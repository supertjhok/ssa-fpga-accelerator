// Own a stopped lane until every distinct dirty species has been serviced.
// Consume the same slot-major, field-major log order as the ARM handler.
`default_nettype none
module lane_b_service (
    input wire clk, rst, init, start, enable, busy, finished, fault,
    input wire scanning, repairing, row_we,
    input wire [8:0] row_index,
    input wire [29:0] row_data,
    input wire [63:0] dirty,
    output logic [5:0] slot,
    input wire [39:0] entry,
    input wire [23:0] minimum, maximum,
    output wire owned, scan, set_bounds, repair, restart,
    output logic [8:0] species,
    output logic [29:0] edges,
    output logic [47:0] limits,
    output logic [31:0] pauses, scans, updates, scan_cycles, repair_cycles,
    output logic error
);
    typedef enum logic [4:0] {IDLE, WAIT_STOP, NEXT_SLOT, READ_LOG, FIELD, MARK, CHECK,
        SCAN_START, SCAN_WAIT, SCALE, PRODUCT, ADD, WIDEN, WRITE_BOUNDS,
        REPAIR_START, REPAIR_WAIT, RESTART} state_t;
    state_t state;
    assign owned = state != IDLE;
    assign scan = state == SCAN_START;
    assign repair = state == REPAIR_START;
    assign set_bounds = state == WRITE_BOUNDS;
    assign restart = state == RESTART;
    (* ram_style="distributed" *) logic [29:0] rows [512];
    always_ff @(posedge clk) if (row_we) rows[row_index] <= row_data;

    logic [63:0] pending;
    logic [39:0] fields;
    logic [511:0] seen;
    logic duplicate;
    // floor(x/10) = (x * ceil(2^27/10)) >> 27 for x through 2^24+8.
    // Partial products keep the constant multiplication off the scan path.
    logic [24:0] x [2];
    logic [35:0] p [2];
    logic [36:0] q [2];
    logic [48:0] sum [2];
    wire [24:0] hi = {1'b0,maximum} + sum[1][48:27];
    always_ff @(posedge clk) begin
        if (rst || init) begin
            state <= IDLE;
            error <= 0;
            pauses <= 0;
            scans <= 0;
            updates <= 0;
            scan_cycles <= 0;
            repair_cycles <= 0;
        end else begin
            if (scanning) scan_cycles <= scan_cycles+1;
            if (repairing) repair_cycles <= repair_cycles+1;
            case (state)
                IDLE: if (start && enable) state <= WAIT_STOP;
                WAIT_STOP: if (!busy) begin
                    if (finished || fault) state <= IDLE;
                    else if (!dirty) begin error <= 1; state <= IDLE; end
                    else begin
                        pauses <= pauses+1;
                        pending <= dirty;
                        seen <= 0;
                        slot <= 0;
                        state <= NEXT_SLOT;
                    end
                end
                NEXT_SLOT: begin
                    if (!pending) state <= RESTART;
                    else if (pending[0]) state <= READ_LOG;
                    else if (!pending[7:0]) begin
                        pending <= pending >> 8;
                        slot <= slot+8;
                    end else begin
                        pending <= pending >> 1;
                        slot <= slot+1;
                    end
                end
                READ_LOG: begin
                    fields <= entry;
                    pending <= pending >> 1;
                    slot <= slot+1;
                    state <= FIELD;
                end
                FIELD: begin
                    fields <= fields >> 10;
                    if (!(fields[39] || fields[29] || fields[19] || fields[9])) state <= NEXT_SLOT;
                    else if (fields[9]) begin
                        species <= fields[8:0];
                        state <= MARK;
                    end
                end
                MARK: begin
                    duplicate <= seen[species];
                    seen[species] <= 1;
                    edges <= rows[species];
                    state <= CHECK;
                end
                CHECK: state <= duplicate ? FIELD : SCAN_START;
                SCAN_START: begin
                    scans <= scans+1;
                    state <= SCAN_WAIT;
                end
                SCAN_WAIT: if (!scanning) begin
                    if (minimum > maximum) begin error <= 1; state <= IDLE; end
                    else state <= SCALE;
                end
                SCALE: begin
                    x[0] <= {1'b0,minimum};
                    x[1] <= {1'b0,maximum}+25'd9;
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
                    for (int i=0; i<2; i++) sum[i] <= p[i]+{q[i],12'b0};
                    state <= WIDEN;
                end
                WIDEN: begin
                    limits[23:0] <= minimum-sum[0][48:27];
                    limits[47:24] <= hi[24] ? 24'hffffff : hi[23:0];
                    state <= WRITE_BOUNDS;
                end
                WRITE_BOUNDS: state <= edges[14:0] == edges[29:15] ? FIELD : REPAIR_START;
                REPAIR_START: begin
                    updates <= updates + (edges[29:15]-edges[14:0]);
                    state <= REPAIR_WAIT;
                end
                REPAIR_WAIT: if (!repairing) state <= fault ? IDLE : FIELD;
                RESTART: state <= WAIT_STOP;
                default: begin error <= 1; state <= IDLE; end
            endcase
        end
    end
endmodule
`default_nettype wire
