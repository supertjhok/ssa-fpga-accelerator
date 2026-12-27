// ZC706 board image with 10G Ethernet (ssa_net.sv): as ssa_zc706_top, plus the UDP mailbox, which
// the ARM sees at 0x4004_0000 (256 KiB) and the PC over UDP. The lane registers stay at 0x4000_0000.
//
// Original description (ssa_zc706_top.sv): the Zynq PS (block design ssa_ps, ARM at 800 MHz) drives the lane array
// (ssa_top) through M_AXI_GP0 -> AXI4-Lite -> ssa_axil, all on FCLK_CLK0 (166.67 MHz for v28, 200 MHz otherwise). The ARM loads
// models and slots, runs the lanes and drains their records; the only package pins are the PS's.
// The record DMA (ssa_top's AXI4 write master) writes records into PS DDR through S_AXI_HP0.
// Register map: stage2/rtl/ssa_regs.sv, at 0x4000_0000 (byte address = 4 x word address).
module ssa_zc706_net_top #(
    parameter int DESIGN_B = 0,
    parameter int SHARE_TABLES = 0,
    parameter int L = 10,
    parameter int BP = 2,
    parameter logic [31:0] IMAGE_ID = 32'h55A00000,
    parameter int MM = 16,
    parameter int NN = 16,
    parameter int NFT = 0,             // rate tables per direct lane (stage2/rtl/rate_table.sv)
    parameter int VXMASK = 0           // lanes built as voxel-slot lanes (stage2/rtl/voxel_lane.sv)
) (
`ifdef SSA_MIG
    input wire sys_clk_p,sys_clk_n,
    inout wire [63:0] ddr3_dq,
    inout wire [7:0] ddr3_dqs_p,ddr3_dqs_n,
    output wire [13:0] ddr3_addr,
    output wire [2:0] ddr3_ba,
    output wire ddr3_ras_n,ddr3_cas_n,ddr3_we_n,ddr3_reset_n,
    output wire [0:0] ddr3_ck_p,ddr3_ck_n,ddr3_cke,ddr3_cs_n,ddr3_odt,
    output wire [7:0] ddr3_dm,
`else
    input  wire        clk_200mhz_p,
    input  wire        clk_200mhz_n,
`endif
    inout  wire        i2c_scl,
    inout  wire        i2c_sda,
    output wire        si5324_rst_n,
    input  wire        sfp_refclk_p,
    input  wire        sfp_refclk_n,
    output wire        sfp_tx_p,
    output wire        sfp_tx_n,
    input  wire        sfp_rx_p,
    input  wire        sfp_rx_n,
    output wire        sfp_tx_disable,
    output wire [3:0]  led,
    inout  wire [14:0] DDR_addr,
    inout  wire [2:0]  DDR_ba,
    inout  wire        DDR_cas_n,
    inout  wire        DDR_ck_n,
    inout  wire        DDR_ck_p,
    inout  wire        DDR_cke,
    inout  wire        DDR_cs_n,
    inout  wire [3:0]  DDR_dm,
    inout  wire [31:0] DDR_dq,
    inout  wire [3:0]  DDR_dqs_n,
    inout  wire [3:0]  DDR_dqs_p,
    inout  wire        DDR_odt,
    inout  wire        DDR_ras_n,
    inout  wire        DDR_reset_n,
    inout  wire        DDR_we_n,
    inout  wire        FIXED_IO_ddr_vrn,
    inout  wire        FIXED_IO_ddr_vrp,
    inout  wire [53:0] FIXED_IO_mio,
    inout  wire        FIXED_IO_ps_clk,
    inout  wire        FIXED_IO_ps_porb,
    inout  wire        FIXED_IO_ps_srstb
);
    wire clk, aresetn;
    wire [31:0] awaddr, wdata, araddr, rdata;
    wire [3:0]  wstrb;
    wire [1:0]  bresp, rresp;
    wire awvalid, awready, wvalid, wready, bvalid, bready, arvalid, arready, rvalid, rready;
    wire [31:0] d_awaddr;
    wire [7:0]  d_awlen, d_wstrb;
    wire [2:0]  d_awsize, d_awprot;
    wire [1:0]  d_awburst, d_bresp;
    wire [3:0]  d_awcache;
    wire [63:0] d_wdata;
    wire d_awvalid, d_awready, d_wlast, d_wvalid, d_wready, d_bvalid, d_bready;

    // The wrapper only exports the HP0 read channels on v14. Match those
    // optional ports by name, keeping earlier write-only wrappers intact.
    wire [31:0] s_dma_araddr;
    wire [7:0] s_dma_arlen;
    wire [2:0] s_dma_arsize=3'd3, s_dma_arprot=3'd0;
    wire [1:0] s_dma_arburst=2'b01;
    wire [1:0] s_dma_rresp;
    wire [3:0] s_dma_arcache=4'b0011, s_dma_arqos=0, s_dma_arregion=0;
    wire s_dma_arlock=0;
    wire s_dma_arvalid,s_dma_arready,s_dma_rlast,s_dma_rvalid,s_dma_rready;
    wire [63:0] s_dma_rdata;
    ssa_ps_wrapper u_ps (.*,
        .DDR_addr, .DDR_ba, .DDR_cas_n, .DDR_ck_n, .DDR_ck_p, .DDR_cke, .DDR_cs_n, .DDR_dm, .DDR_dq,
        .DDR_dqs_n, .DDR_dqs_p, .DDR_odt, .DDR_ras_n, .DDR_reset_n, .DDR_we_n,
        .FIXED_IO_ddr_vrn, .FIXED_IO_ddr_vrp, .FIXED_IO_mio, .FIXED_IO_ps_clk, .FIXED_IO_ps_porb,
        .FIXED_IO_ps_srstb,
        .pl_clk(clk), .pl_aresetn(aresetn),
        .m_axil_awaddr(awaddr), .m_axil_awprot(), .m_axil_awvalid(awvalid), .m_axil_awready(awready),
        .m_axil_wdata(wdata), .m_axil_wstrb(wstrb), .m_axil_wvalid(wvalid), .m_axil_wready(wready),
        .m_axil_bresp(bresp), .m_axil_bvalid(bvalid), .m_axil_bready(bready),
        .m_axil_araddr(araddr), .m_axil_arprot(), .m_axil_arvalid(arvalid), .m_axil_arready(arready),
        .m_axil_rdata(rdata), .m_axil_rresp(rresp), .m_axil_rvalid(rvalid), .m_axil_rready(rready),
        .s_dma_awaddr(d_awaddr), .s_dma_awlen(d_awlen), .s_dma_awsize(d_awsize), .s_dma_awburst(d_awburst),
        .s_dma_awcache(d_awcache), .s_dma_awprot(d_awprot), .s_dma_awlock(1'b0), .s_dma_awqos(4'd0),
        .s_dma_awregion(4'd0), .s_dma_awvalid(d_awvalid), .s_dma_awready(d_awready),
        .s_dma_wdata(d_wdata), .s_dma_wstrb(d_wstrb), .s_dma_wlast(d_wlast), .s_dma_wvalid(d_wvalid),
        .s_dma_wready(d_wready), .s_dma_bresp(d_bresp), .s_dma_bvalid(d_bvalid), .s_dma_bready(d_bready));

    logic rst;
    always_ff @(posedge clk) rst <= !aresetn;

    wire        bus_we, bus_re, bus_rvalid;
    wire [16:0] bus_addr;
    wire [31:0] bus_wdata, bus_rdata;
    // byte address bit 18 selects the mailbox
    wire        mb_sel = bus_addr[16];
    wire        t_rvalid, mb_rvalid;
    wire [31:0] t_rdata, mb_rdata;
    assign bus_rvalid = t_rvalid | mb_rvalid;
    assign bus_rdata  = mb_rvalid ? mb_rdata : t_rdata;

    ssa_axil #(.AW(17)) u_axil (
        .clk, .rst,
        .s_awaddr(awaddr), .s_awvalid(awvalid), .s_awready(awready),
        .s_wdata(wdata), .s_wstrb(wstrb), .s_wvalid(wvalid), .s_wready(wready),
        .s_bresp(bresp), .s_bvalid(bvalid), .s_bready(bready),
        .s_araddr(araddr), .s_arvalid(arvalid), .s_arready(arready),
        .s_rdata(rdata), .s_rresp(rresp), .s_rvalid(rvalid), .s_rready(rready),
        .bus_we, .bus_re, .bus_addr, .bus_wdata, .bus_rdata, .bus_rvalid);

    wire dram_req,dram_wr,dram_ack,dram_bad,dram_ready,recal;
    wire [15:0] dram_line;
    wire hold_reads;
    wire [255:0] dram_payload,dram_result;
    wire [31:0] thermal;
`ifdef SSA_MIG
    wire ui_clk,ui_rst,calibrated,sys_rst,app_en,app_rdy,app_wdf_wren,app_wdf_rdy;
    wire [27:0] app_addr;
    wire [2:0] app_cmd;
    wire [511:0] app_wdf_data,app_rd_data;
    wire app_rd_data_valid,app_rd_data_end;
    wire [11:0] temperature;
    wire [7:0] recal_count;
    logic [7:0] stretch;
    always_ff @(posedge clk)
        if (rst) stretch <= 0;
        else if (recal) stretch <= 255;
        else if (|stretch) stretch <= stretch-1'b1;
    zc706_ddr_recal u_ddr_recal (.cpu_reset(1'b0),.recal_req(|stretch),.sys_rst,.recal_count);
    zc706_mig u_mig (
        .sys_clk_p,.sys_clk_n,.sys_rst,.device_temp(temperature),.ui_clk,
        .ui_clk_sync_rst(ui_rst),.init_calib_complete(calibrated),
        .ddr3_dq,.ddr3_dqs_p,.ddr3_dqs_n,.ddr3_addr,.ddr3_ba,.ddr3_ras_n,.ddr3_cas_n,
        .ddr3_we_n,.ddr3_reset_n,.ddr3_ck_p,.ddr3_ck_n,.ddr3_cke,.ddr3_cs_n,.ddr3_odt,.ddr3_dm,
        .app_addr,.app_cmd,.app_en,.app_rdy,.app_wdf_data,.app_wdf_wren,
        .app_wdf_end(app_wdf_wren),.app_wdf_mask(64'd0),.app_wdf_rdy,
        .app_rd_data,.app_rd_data_valid,.app_rd_data_end,
        .app_sr_req(1'b0),.app_ref_req(1'b0),.app_zq_req(1'b0),
        .app_sr_active(),.app_ref_ack(),.app_zq_ack());
    ssa_mig_bridge #(.PIPE(DESIGN_B>=7)) u_bridge (.clk,.rst,.ui_clk,.ui_rst,.calibrated,.temperature,.recal_count,
        .hold_reads,.req(dram_req),.wr(dram_wr),.line(dram_line),.payload(dram_payload),.result(dram_result),
        .ack(dram_ack),.bad(dram_bad),.ready(dram_ready),.thermal,
        .app_addr,.app_cmd,.app_en,.app_rdy,.app_wdf_data,.app_wdf_wren,.app_wdf_rdy,
        .app_rd_data,.app_rd_data_valid,.app_rd_data_end);
`else
    assign {dram_ack,dram_bad,dram_ready,dram_result,thermal} = '0;
`endif
    if (DESIGN_B) begin : g_b
        if (DESIGN_B >= 3) begin : g_ddr
            lane_b_ddr #(.IMAGE_ID(IMAGE_ID), .AUTO(DESIGN_B>=4), .HP(DESIGN_B>=5),.MIG(DESIGN_B>=6),.PIPE(DESIGN_B>=7),.FLOW(DESIGN_B>=8),.WIDE(DESIGN_B>=9),.PREFETCH(DESIGN_B>=10),.PAIR(DESIGN_B>=11),.QUAD(DESIGN_B>=12),.BURST(DESIGN_B>=13),.II2(DESIGN_B>=14),.WINDOW(DESIGN_B>=15),.COMPACT(DESIGN_B>=16),.GUARD(DESIGN_B>=17),.EXT(DESIGN_B>=18),.SPARSE(DESIGN_B>=19),.OVERLAP(DESIGN_B>=20),.PARALLEL(DESIGN_B>=21),.THIN(DESIGN_B>=22),.OFFSET(DESIGN_B>=23),.RESTORE(DESIGN_B>=24),.RAPID(DESIGN_B>=25)) u_b (
                .hold_reads,.dram_req,.dram_wr,.dram_line,.dram_payload,.dram_ack,.dram_result,.dram_bad,.dram_ready,.thermal,.recal,
                .hp_araddr(s_dma_araddr),.hp_arlen(s_dma_arlen),.hp_arvalid(s_dma_arvalid),
                .hp_arready(s_dma_arready),.hp_rdata(s_dma_rdata),.hp_rvalid(s_dma_rvalid),
                .hp_rlast(s_dma_rlast),.hp_rready(s_dma_rready),.hp_rresp(s_dma_rresp),.clk, .rst, .bus_we(bus_we && !mb_sel),
                .bus_re(bus_re && !mb_sel), .bus_addr(bus_addr[11:0]), .bus_wdata,
                .bus_rdata(t_rdata), .bus_rvalid(t_rvalid));
        end else if (DESIGN_B == 2) begin : g_paged
            lane_b_paged #(.IMAGE_ID(IMAGE_ID)) u_b (.clk, .rst, .bus_we(bus_we && !mb_sel),
                .bus_re(bus_re && !mb_sel), .bus_addr(bus_addr[11:0]), .bus_wdata,
                .bus_rdata(t_rdata), .bus_rvalid(t_rvalid));
        end else if (L == 1) begin : g_single
            lane_b u_b (.clk, .rst, .bus_we(bus_we && !mb_sel), .bus_re(bus_re && !mb_sel),
                .bus_addr(bus_addr[11:0]), .bus_wdata, .bus_rdata(t_rdata), .bus_rvalid(t_rvalid));
        end else begin : g_array
            lane_b_array #(.L(L), .IMAGE_ID(IMAGE_ID), .SHARE_TABLES(SHARE_TABLES != 0)) u_array (.clk, .rst,
                .bus_we(bus_we && !mb_sel), .bus_re(bus_re && !mb_sel),
                .bus_addr(bus_addr[15:0]), .bus_wdata, .bus_rdata(t_rdata), .bus_rvalid(t_rvalid));
        end
        assign {d_awaddr,d_awlen,d_awsize,d_awburst,d_awcache,d_awprot,d_awvalid,
                d_wdata,d_wstrb,d_wlast,d_wvalid,d_bready} = '0;
    end else ssa_top #(.L(L), .BP(BP), .NFT(NFT), .VXMASK(16'(VXMASK))) u_top (
        .clk, .rst, .bus_we(bus_we && !mb_sel), .bus_re(bus_re && !mb_sel), .bus_addr(bus_addr[11:0]),
        .bus_wdata, .bus_rdata(t_rdata), .bus_rvalid(t_rvalid),
        .m_awaddr(d_awaddr), .m_awlen(d_awlen), .m_awsize(d_awsize), .m_awburst(d_awburst),
        .m_awcache(d_awcache), .m_awprot(d_awprot), .m_awvalid(d_awvalid), .m_awready(d_awready),
        .m_wdata(d_wdata), .m_wstrb(d_wstrb), .m_wlast(d_wlast), .m_wvalid(d_wvalid), .m_wready(d_wready),
        .m_bresp(d_bresp), .m_bvalid(d_bvalid), .m_bready(d_bready));

    ssa_net #(.IMAGE_ID(IMAGE_ID), .L(L), .M(MM), .N(NN), .FCLK_DIV6(DESIGN_B>=19)) u_net (
`ifdef SSA_MIG
        .clk_200mhz_p(1'b0),.clk_200mhz_n(1'b0),
`else
        .clk_200mhz_p, .clk_200mhz_n,
`endif
        .i2c_scl, .i2c_sda, .si5324_rst_n, .sfp_refclk_p, .sfp_refclk_n,
        .sfp_tx_p, .sfp_tx_n, .sfp_rx_p, .sfp_rx_n, .sfp_tx_disable, .led,
        .clk, .mb_we(bus_we && mb_sel), .mb_re(bus_re && mb_sel), .mb_addr(bus_addr[15:0]),
        .mb_wdata(bus_wdata), .mb_rdata, .mb_rvalid);
endmodule
