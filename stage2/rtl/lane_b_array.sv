// GP0 word pages 0..3 address independent lanes. Page F broadcasts the
// common model. Its start command carries a lane mask in the low bits.
// Read F001 for one status byte per lane. AXI-Lite holds one read in flight.
`default_nettype none
module lane_b_array #(
    parameter int L = 4,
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
    logic [L-1:0][7:0] status;
    for (genvar i=0; i<L; i++) begin : g_lane
        logic we, re;
        logic [11:0] addr;
        logic [31:0] wd;
        wire broadcast = page == 15 && (bus_addr[11:0] != 1 || bus_wdata[i]);
        always_ff @(posedge clk) begin
            we <= !rst && bus_we && (page == i || broadcast);
            re <= !rst && bus_re && (page == i || all_status);
            addr <= bus_addr[11:0];
            wd <= bus_wdata;
        end
        lane_b #(.IMAGE_ID(IMAGE_ID)) u_b (.clk, .rst, .bus_we(we), .bus_re(re),
            .bus_addr(addr), .bus_wdata(wd), .bus_rdata(data[i]), .bus_rvalid(response[i]));
        assign status[i] = data[i][7:0];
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
`default_nettype wire
