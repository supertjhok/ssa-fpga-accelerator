// GP0 word pages 0..L-1 address independent lanes. Page F broadcasts the
// common model. Its start command carries a lane mask in the low bits.
// F001 returns 8 bits per lane on v8, 6 on five-lane releases.
`default_nettype none
module lane_b_array #(
    parameter int L = 4,
    parameter bit SHARE_TABLES = 0,
    parameter logic [31:0] IMAGE_ID = 32'h55B40401
) (
    input wire clk, rst, bus_we, bus_re,
    input wire [15:0] bus_addr,
    input wire [31:0] bus_wdata,
    output logic [31:0] bus_rdata,
    output logic bus_rvalid
);
    wire [3:0] page = bus_addr[15:12];
    wire all_status = bus_addr == 16'hf001;
    wire [L-1:0] response;
    wire [31:0] data [L];
    localparam int BITS = L == 5 ? 6 : 8;
    wire [L-1:0][BITS-1:0] status;
    wire [13:0] edge_index [L];
    wire [11:0] rx_index [L], edge_q [L];
    wire [119:0] desc_q [L], desc_data [L];
    wire [L-1:0] edge_load, desc_load;
    logic [31:0] wd [L];
    for (genvar i=0; i<L; i++) begin : g_lane
        localparam bit PAIRED = SHARE_TABLES && i < 2*(L/2);
        logic we, re;
        logic [11:0] addr;
        wire broadcast = page == 15 && (bus_addr[11:0] != 1 || bus_wdata[i]);
        always_ff @(posedge clk) begin
            we <= !rst && bus_we && (page == i || broadcast);
            re <= !rst && bus_re && (page == i || all_status);
            addr <= bus_addr[11:0];
            wd[i] <= bus_wdata;
        end
        lane_b #(.IMAGE_ID(IMAGE_ID), .SHARED(PAIRED), .PIPE_RAM(L == 5)) u_b (
            .clk, .rst, .bus_we(we), .bus_re(re),
            .bus_addr(addr), .bus_wdata(wd[i]), .bus_rdata(data[i]), .bus_rvalid(response[i]),
            .edge_read(edge_index[i]), .desc_read(rx_index[i]), .shared_edge_q(edge_q[i]),
            .shared_desc_q(desc_q[i]), .edge_load(edge_load[i]), .desc_load(desc_load[i]),
            .desc_data(desc_data[i]));
        assign status[i] = data[i][BITS-1:0];
        if (!PAIRED) begin
            assign edge_q[i] = '0;
            assign desc_q[i] = '0;
        end else if (i%2 == 0) begin : g_tables
            // Only broadcast writes during model initialization. Port A
            // switches to read mode before either lane starts.
            lane_b_table #(.AW(12), .DW(120)) descriptors (
                .clk, .we(desc_load[i] && desc_load[i+1]), .wa(wd[i][11:0]), .d(desc_data[i]),
                .a(rx_index[i]), .b(rx_index[i+1]), .qa(desc_q[i]), .qb(desc_q[i+1]));
            lane_b_table #(.AW(14), .DW(12)) dependencies (
                .clk, .we(edge_load[i] && edge_load[i+1]), .wa(wd[i][13:0]), .d(wd[i][25:14]),
                .a(edge_index[i]), .b(edge_index[i+1]), .qa(edge_q[i]), .qb(edge_q[i+1]));
        end
    end
    logic packed_read;
    logic [31:0] selected;
    always_comb begin
        selected = 0;
        for (int i=0; i<L; i++)
            selected |= data[i] & {32{response[i]}};
    end
    always_ff @(posedge clk) begin
        if (bus_re) packed_read <= all_status;
        bus_rvalid <= !rst && ((|response) || (bus_re && page >= L && !all_status));
        bus_rdata <= (|response) ? (packed_read ? 32'(status) : selected) : '0;
    end
endmodule

module lane_b_table #(parameter int AW=12, DW=120) (
    input wire clk, we,
    input wire [AW-1:0] wa, a, b,
    input wire [DW-1:0] d,
    output logic [DW-1:0] qa, qb
);
    (* ram_style="block" *) logic [DW-1:0] mem [0:(1<<AW)-1];
    wire [AW-1:0] addr = we ? wa : a;
    always_ff @(posedge clk) begin
        if (we) mem[addr] <= d;
        qa <= mem[addr];
    end
    always_ff @(posedge clk) qb <= mem[b];
endmodule
`default_nettype wire
