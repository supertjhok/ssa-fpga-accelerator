// W7 hierarchical inverse CDF. The global tree selects one of 128 blocks.
// A resident hit continues down a 4096-leaf tree without another GP0 request.
// A miss returns the exact residual for the PS DDR subtree. Never redraw.
`default_nettype none
module lane_b_paged #(parameter logic [31:0] IMAGE_ID = 32'h55B70101) (
    input wire clk, rst, bus_we, bus_re,
    input wire [11:0] bus_addr,
    input wire [31:0] bus_wdata,
    output logic [31:0] bus_rdata,
    output logic bus_rvalid
);
    logic [63:0] payload, target, saved;
    logic [7:0] pinned;
    logic launch, waiting, outstanding;
    logic [31:0] result;
    wire [6:0] block_id;
    wire [11:0] local_id;
    wire [63:0] residual;
    wire parent_valid, child_valid;
    wire hit = pinned[7] && pinned[6:0] == block_id;
    wire patch = bus_we && bus_addr == 6;
    wire [31:0] chosen = {12'd0,hit,block_id,12'b0};
    lane_b_select #(.DEPTH(7)) root (
        .clk, .reset(rst), .wr_valid(bus_we && bus_addr == 4), .wr_ready(),
        .wr_node(bus_wdata[6:0]), .wr_left(payload), .patch, .leaf(bus_wdata[18:12]),
        .delta(payload), .valid(launch), .ready(), .target,
        .out_valid(parent_valid), .reaction(block_id), .remainder(residual));
    lane_b_select sel (
        .clk, .reset(rst), .wr_valid(bus_we && bus_addr == 5), .wr_ready(),
        .wr_node(bus_wdata[11:0]), .wr_left(payload),
        .patch(patch && pinned[7] && pinned[6:0] == bus_wdata[18:12]),
        .leaf(bus_wdata[11:0]), .delta(payload), .valid(parent_valid && hit),
        .ready(), .target(residual), .out_valid(child_valid), .reaction(local_id), .remainder());

    // The AXI adapter admits one transfer at a time. A blocking result read
    // completes only after selection. Never hold writes while a read is pending.
    always_ff @(posedge clk) begin
        bus_rvalid <= 0;
        launch <= 0;
        if (rst) begin
            waiting <= 0;
            outstanding <= 0;
            pinned <= 0;
        end else begin
            if (bus_we) case (bus_addr)
                1: pinned <= bus_wdata[7:0];
                2: payload[31:0] <= bus_wdata;
                3: payload[63:32] <= bus_wdata;
                7: begin
                    target <= {bus_wdata,payload[31:0]};
                    launch <= 1;
                    outstanding <= 1;
                end
                default: ;
            endcase
            if (parent_valid) begin
                saved <= residual;
                result <= chosen;
                if (!hit) outstanding <= 0;
            end
            if (child_valid) begin
                result[11:0] <= local_id;
                outstanding <= 0;
            end
            if (bus_re && bus_addr == 8 && outstanding) waiting <= 1;
            else if (bus_re || (waiting && !outstanding)) begin
                waiting <= 0;
                bus_rvalid <= 1;
                if (waiting) bus_rdata <= result;
                else case (bus_addr)
                    0: bus_rdata <= IMAGE_ID;
                    8: bus_rdata <= result;
                    9: bus_rdata <= saved[31:0];
                    10: bus_rdata <= saved[63:32];
                    default: bus_rdata <= 0;
                endcase
            end
        end
    end
endmodule
`default_nettype wire
