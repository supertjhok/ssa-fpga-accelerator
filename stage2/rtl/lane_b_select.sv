// W7 inverse CDF. Each internal node stores its LEFT subtree mass.
// Load nodes 1..2^DEPTH-1 in binary heap order. The caller supplies a
// uniform target in [0,total) for this tree. Zero-mass leaves are legal.
// Hold wr_valid through wr_ready. Writes quiesce and drain the pipeline
// before changing any node. Keep requests off during a multi-word update.
`default_nettype none
module lane_b_select #(parameter int DEPTH = 12, parameter bit LATE_MUX = 0, II2 = 0, PARALLEL = 0) (
    input wire clk,
    input wire reset,
    input wire wr_valid,
    output wire wr_ready,
    input wire [DEPTH-1:0] wr_node,
    input wire [63:0] wr_left,
    // During a drained repair, update every affected left sum in parallel.
    // II2 forwards a simultaneous patch read and write. Otherwise allow
    // three clocks for read, add and write before the next patch.
    input wire patch,
    input wire [DEPTH-1:0] leaf,
    input wire [63:0] delta,
    input wire valid,
    output wire ready,
    input wire [63:0] target,
    output wire out_valid,
    output wire [DEPTH-1:0] reaction,
    output wire [63:0] remainder
);
    wire [63:0] residual [DEPTH+1];
    wire [DEPTH-1:0] prefix [DEPTH+1];
    logic [2*DEPTH-1:0] busy;
    assign residual[0] = target;
    assign prefix[0] = '0;
    logic patch_q, store;
    logic [DEPTH-1:0] leaf_q, leaf_commit;
    wire [DEPTH-1:0] leaf_w = PARALLEL ? leaf_commit : leaf_q;
    logic [63:0] change;
    always_ff @(posedge clk) begin
        patch_q <= !reset && patch;
        store <= !reset && patch_q;
        if (patch) leaf_q <= leaf;
        leaf_commit <= leaf_q;
        change <= delta;
    end
    assign ready = !reset && !wr_valid && !patch && !patch_q && !store;
    assign wr_ready = !reset && !(|busy);
    always_ff @(posedge clk)
        if (reset) busy <= '0;
        else busy <= {busy[2*DEPTH-2:0], valid && ready};
    assign out_valid = busy[2*DEPTH-1];
    assign reaction = prefix[DEPTH];
    assign remainder = residual[DEPTH];

    for (genvar d=0; d<DEPTH; d++) begin : g_level
        localparam int SIZE = 1 << d;
        localparam int AW = d == 0 ? 1 : d;
        wire [AW-1:0] read_addr = d == 0 ? '0 : prefix[d][AW-1:0];
        wire [AW-1:0] write_addr = d == 0 ? '0 : wr_node[AW-1:0];
        // At depth d the top d bits address the node. The following
        // bit says whether the updated leaf contributes to its left mass.
        localparam int SIDE = DEPTH-1-d;
        wire [AW-1:0] patch_addr = d == 0 ? '0 : AW'(leaf >> (SIDE+1));
        wire [AW-1:0] store_addr = d == 0 ? '0 : AW'(leaf_w >> (SIDE+1));
        // Mux the two sources ahead of a single RAM write port. A
        // separate if/else write for each address infers replicated RAM.
        wire wr = store ? !leaf_w[SIDE] : wr_valid && wr_ready && (wr_node >> d) == 1;
        wire [AW-1:0] index = store ? store_addr : write_addr;
        logic [63:0] mem [SIZE];
        logic [63:0] revised;
        logic collision, adjacent;
        logic [63:0] forwarded;
        wire [AW-1:0] pending_addr = d == 0 ? '0 : AW'(leaf_q >> (SIDE+1));
        logic [63:0] left, value;
        logic [DEPTH-1:0] path, next_path;
        wire [64:0] difference = {1'b0,value} - {1'b0,left};
        always_ff @(posedge clk) begin
            if (wr) mem[index] <= store ? revised : wr_left;
            left <= mem[patch ? patch_addr : read_addr];
            // Modular subtraction handles decreases. The global sum is
            // checked by the repair controller before resuming issue.
            // The old left value can be undefined on a same-address
            // BRAM collision. Keep the prior write until the next add.
            collision <= patch && store && !leaf_w[SIDE] && patch_addr==store_addr;
            // Adjacent and two-apart writes can both alias this level.
            // Only left-child deltas count. The newest hit wins.
            adjacent <= patch && patch_q && !leaf_q[SIDE] && patch_addr==pending_addr;
            forwarded <= revised;
            if (PARALLEL && patch_q)
                revised <= (adjacent ? revised : collision ? forwarded : left) + change;
            else if (!II2 || patch_q) revised <= (II2 && collision ? revised : left) + change;
            value <= residual[d];
            path <= prefix[d];
            // Borrow selects the left child. Equality goes right, even
            // when the left subtree is empty.
            next_path <= (path << 1) | DEPTH'(!difference[64]);
        end
        if (LATE_MUX) begin : late
            // Register both candidates. Select in parallel with the next
            // address read, keeping the 64-way borrow fanout off the
            // RAM-to-subtractor path without changing selector latency.
            (* keep="true" *) logic [63:0] saved, reduced;
            logic borrow;
            always_ff @(posedge clk) begin
                saved <= value;
                reduced <= difference[63:0];
                borrow <= difference[64];
            end
            assign residual[d+1] = borrow ? saved : reduced;
        end else begin : early
            logic [63:0] next_value;
            always_ff @(posedge clk) next_value <= difference[64] ? value : difference[63:0];
            assign residual[d+1] = next_value;
        end
        assign prefix[d+1] = next_path;
    end
endmodule
`default_nettype wire
