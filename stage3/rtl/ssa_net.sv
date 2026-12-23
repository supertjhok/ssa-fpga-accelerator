// 10G Ethernet for the SSA images: SFP+ cage P2 (GTX X0Y10, 10GBASE-R) -> MAC -> IP/UDP/ARP
// (verilog-ethernet, as FDFD_PE's images use it) -> the UDP mailbox (ssa_net_mbox.sv). The PHY
// wrapper, gearbox shim and Si5324 start-up are FDFD_PE's (boards/zc706/rtl), unchanged; the
// production settings are those of FDFD_PE's tier-4V+ top (no VIO).
// Board address 169.254.241.2 (link-local, as FDFD_PE), UDP port 1234.
module ssa_net #(
    parameter logic [31:0] IMAGE_ID = 32'h55A00000,
    parameter int          L        = 10,
    parameter int          M        = 16,
    parameter int          N        = 16,
    parameter bit          FCLK_DIV6 = 0
) (
    input  wire        clk_200mhz_p,
    input  wire        clk_200mhz_n,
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
    // ARM side of the mailbox
    input  wire        clk,
    input  wire        mb_we,
    input  wire        mb_re,
    input  wire [15:0] mb_addr,
    input  wire [31:0] mb_wdata,
    output wire [31:0] mb_rdata,
    output wire        mb_rvalid
);
    // ---- clocks: 200 MHz LVDS -> 125 MHz (I2C, GT DRP) and 156.25 MHz (MAC, UDP, mailbox) ----
    wire clk_200m_ibufg, clkfb, mmcm_locked, clk_125m_raw, clk_156m_raw, clk_125m, clk_156m;
`ifdef SSA_MIG
    // MIG owns the LVDS pair. Keep the network and mailbox alive on
    // PS FCLK0 even when recalibration halts the MIG user clock.
    assign clk_200m_ibufg = clk;
`else
    IBUFGDS #(.DIFF_TERM("FALSE"), .IBUF_LOW_PWR("FALSE")) u_sysclk_ibuf (
        .I(clk_200mhz_p), .IB(clk_200mhz_n), .O(clk_200m_ibufg));
`endif
    // Keep the 1250 MHz VCO at either 200 or 166 2/3 MHz input.
    MMCME2_BASE #(.BANDWIDTH("OPTIMIZED"), .CLKIN1_PERIOD(FCLK_DIV6 ? 6.0 : 5.0),
                  .CLKFBOUT_MULT_F(FCLK_DIV6 ? 7.5 : 6.25), .DIVCLK_DIVIDE(1),
                  .CLKOUT0_DIVIDE_F(10.0), .CLKOUT1_DIVIDE(8)) u_sys_mmcm (
        .CLKIN1(clk_200m_ibufg), .CLKFBIN(clkfb), .CLKFBOUT(clkfb), .CLKOUT0(clk_125m_raw),
        .CLKOUT1(clk_156m_raw), .PWRDWN(1'b0), .RST(1'b0), .LOCKED(mmcm_locked),
        .CLKFBOUTB(), .CLKOUT0B(), .CLKOUT1B(), .CLKOUT2(), .CLKOUT2B(), .CLKOUT3(), .CLKOUT3B(),
        .CLKOUT4(), .CLKOUT5(), .CLKOUT6());
    BUFG u_bufg_125m (.I(clk_125m_raw), .O(clk_125m));
    BUFG u_bufg_156m (.I(clk_156m_raw), .O(clk_156m));
    wire rst_125m, rst_156m;
    sync_reset #(.N(4)) u_rst_125m (.clk(clk_125m), .rst(!mmcm_locked), .out(rst_125m));
    sync_reset #(.N(4)) u_rst_156m (.clk(clk_156m), .rst(!mmcm_locked), .out(rst_156m));

    // ---- Si5324 (156.25 MHz SFP reference) over I2C, then release the GT ----
    // Q12 inverts AA18 before the SFP's TX_DISABLE: 1 enables the transmitter.
    assign si5324_rst_n   = !rst_125m;
    assign sfp_tx_disable = 1'b1;
    wire i2c_scl_o, i2c_scl_t, i2c_sda_o, i2c_sda_t;
    assign i2c_scl = i2c_scl_t ? 1'bz : i2c_scl_o;
    assign i2c_sda = i2c_sda_t ? 1'bz : i2c_sda_o;

    reg [25:0] por_timer = 0;
    reg si_start = 1'b0, si_started = 1'b0, si_done = 1'b0, gt_soft_reset = 1'b1, nack = 1'b0;
    wire si_busy, i2c_busy, i2c_missed_ack;
    always @(posedge clk_125m) begin
        si_start <= 1'b0;
        if (i2c_missed_ack) nack <= 1'b1;
        if (!si_started) begin
            if (por_timer < 26'd1_250_000) por_timer <= por_timer + 1'b1;       // 10 ms after reset
            else begin si_start <= 1'b1; si_started <= 1'b1; por_timer <= 0; end
        end else if (!si_done) begin
            if (por_timer < 26'd100) por_timer <= por_timer + 1'b1;
            else if (!si_busy && !i2c_busy) begin si_done <= 1'b1; por_timer <= 0; end
        end else if (por_timer < 26'd31_250_000) por_timer <= por_timer + 1'b1;  // 250 ms: Si5324 ICAL
        else gt_soft_reset <= 1'b0;
        if (rst_125m) begin
            por_timer <= 0; si_start <= 1'b0; si_started <= 1'b0; si_done <= 1'b0; gt_soft_reset <= 1'b1;
            nack <= 1'b0;
        end
    end

    wire [6:0] c_addr;
    wire c_start, c_read, c_write, c_wm, c_stop, c_valid, c_ready;
    wire [7:0] d_out;
    wire d_valid, d_ready, d_last;
    zc706_si5324_init u_si5324_init (
        .clk(clk_125m), .rst(rst_125m), .cmd_address(c_addr), .cmd_start(c_start), .cmd_read(c_read),
        .cmd_write(c_write), .cmd_write_multiple(c_wm), .cmd_stop(c_stop), .cmd_valid(c_valid),
        .cmd_ready(c_ready), .data_out(d_out), .data_out_valid(d_valid), .data_out_ready(d_ready),
        .data_out_last(d_last), .busy(si_busy), .start(si_start));
    i2c_master u_i2c_master (
        .clk(clk_125m), .rst(rst_125m), .cmd_address(c_addr), .cmd_start(c_start), .cmd_read(c_read),
        .cmd_write(c_write), .cmd_write_multiple(c_wm), .cmd_stop(c_stop), .cmd_valid(c_valid),
        .cmd_ready(c_ready), .data_in(d_out), .data_in_valid(d_valid), .data_in_ready(d_ready),
        .data_in_last(d_last), .data_out(), .data_out_valid(), .data_out_ready(1'b1), .data_out_last(),
        .scl_i(i2c_scl), .scl_o(i2c_scl_o), .scl_t(i2c_scl_t), .sda_i(i2c_sda), .sda_o(i2c_sda_o),
        .sda_t(i2c_sda_t), .busy(i2c_busy), .bus_control(), .bus_active(), .missed_ack(i2c_missed_ack),
        .prescale(16'd312), .stop_on_idle(1'b1));

    // ---- 10GBASE-R PHY ----
    wire phy_tx_clk, phy_tx_rst, phy_rx_clk, phy_rx_rst;
    wire [63:0] xgmii_txd, xgmii_rxd;
    wire [7:0]  xgmii_txc, xgmii_rxc;
    wire qpll_lock, tx_fsm_done, rx_fsm_done, rx_block_lock, rx_status;
    zc706_10g_phy_wrapper u_phy_wrap (
        .drp_clk_125m(clk_125m), .soft_reset(gt_soft_reset), .gt_loopback(3'd0), .gt_rxlpmen(1'b1),
        .gt_txpolarity(1'b0), .gt_rxpolarity(1'b0),
        .q1_clk1_gtrefclk_p(sfp_refclk_p), .q1_clk1_gtrefclk_n(sfp_refclk_n),
        .sfp_tx_p, .sfp_tx_n, .sfp_rx_p, .sfp_rx_n,
        .phy_tx_clk, .phy_tx_rst, .phy_rx_clk, .phy_rx_rst,
        .xgmii_txd, .xgmii_txc, .xgmii_rxd, .xgmii_rxc,
        .qpll_lock, .qpll_refclklost(), .tx_mmcm_locked_out(), .rx_mmcm_locked_out(),
        .tx_fsm_done, .rx_fsm_done, .rx_block_lock, .rx_high_ber(), .rx_status,
        .txusrclk2_out(), .rxusrclk2_out(), .rx_bitslip_out());

    // ---- MAC + FIFOs ----
    wire [63:0] tx_axis_tdata, rx_axis_tdata;
    wire [7:0]  tx_axis_tkeep, rx_axis_tkeep;
    wire tx_axis_tvalid, tx_axis_tready, tx_axis_tlast, tx_axis_tuser;
    wire rx_axis_tvalid, rx_axis_tready, rx_axis_tlast, rx_axis_tuser;
    eth_mac_10g_fifo #(
        .DATA_WIDTH(64), .AXIS_DATA_WIDTH(64), .ENABLE_PADDING(1), .ENABLE_DIC(1), .MIN_FRAME_LENGTH(64),
        .TX_FIFO_DEPTH(16384), .TX_FIFO_RAM_PIPELINE(1), .TX_FRAME_FIFO(1),
        .RX_FIFO_DEPTH(16384), .RX_FIFO_RAM_PIPELINE(1), .RX_FRAME_FIFO(1), .PTP_TS_ENABLE(0)
    ) u_mac_10g (
        .rx_clk(phy_rx_clk), .rx_rst(phy_rx_rst), .tx_clk(phy_tx_clk), .tx_rst(phy_tx_rst),
        .logic_clk(clk_156m), .logic_rst(rst_156m), .ptp_sample_clk(clk_156m),
        .tx_axis_tdata, .tx_axis_tkeep, .tx_axis_tvalid, .tx_axis_tready, .tx_axis_tlast, .tx_axis_tuser,
        .m_axis_tx_ptp_ts_96(), .m_axis_tx_ptp_ts_tag(), .m_axis_tx_ptp_ts_valid(), .m_axis_tx_ptp_ts_ready(1'b1),
        .rx_axis_tdata, .rx_axis_tkeep, .rx_axis_tvalid, .rx_axis_tready, .rx_axis_tlast, .rx_axis_tuser,
        .xgmii_rxd, .xgmii_rxc, .xgmii_txd, .xgmii_txc,
        .tx_error_underflow(), .tx_fifo_overflow(), .tx_fifo_bad_frame(), .tx_fifo_good_frame(),
        .rx_error_bad_frame(), .rx_error_bad_fcs(), .rx_fifo_overflow(), .rx_fifo_bad_frame(),
        .rx_fifo_good_frame(),
        .ptp_ts_96(96'd0), .ptp_ts_step(1'b0), .cfg_ifg(8'd12), .cfg_tx_enable(1'b1), .cfg_rx_enable(1'b1));

    // ---- Ethernet framing ----
    wire rx_eth_hdr_valid, rx_eth_hdr_ready, tx_eth_hdr_valid, tx_eth_hdr_ready;
    wire [47:0] rx_eth_dest_mac, rx_eth_src_mac, tx_eth_dest_mac, tx_eth_src_mac;
    wire [15:0] rx_eth_type, tx_eth_type;
    wire [63:0] rx_eth_tdata, tx_eth_tdata;
    wire [7:0]  rx_eth_tkeep, tx_eth_tkeep;
    wire rx_eth_tvalid, rx_eth_tready, rx_eth_tlast, rx_eth_tuser;
    wire tx_eth_tvalid, tx_eth_tready, tx_eth_tlast, tx_eth_tuser;
    eth_axis_rx #(.DATA_WIDTH(64)) u_eth_rx (
        .clk(clk_156m), .rst(rst_156m),
        .s_axis_tdata(rx_axis_tdata), .s_axis_tkeep(rx_axis_tkeep), .s_axis_tvalid(rx_axis_tvalid),
        .s_axis_tready(rx_axis_tready), .s_axis_tlast(rx_axis_tlast), .s_axis_tuser(rx_axis_tuser),
        .m_eth_hdr_valid(rx_eth_hdr_valid), .m_eth_hdr_ready(rx_eth_hdr_ready),
        .m_eth_dest_mac(rx_eth_dest_mac), .m_eth_src_mac(rx_eth_src_mac), .m_eth_type(rx_eth_type),
        .m_eth_payload_axis_tdata(rx_eth_tdata), .m_eth_payload_axis_tkeep(rx_eth_tkeep),
        .m_eth_payload_axis_tvalid(rx_eth_tvalid), .m_eth_payload_axis_tready(rx_eth_tready),
        .m_eth_payload_axis_tlast(rx_eth_tlast), .m_eth_payload_axis_tuser(rx_eth_tuser),
        .busy(), .error_header_early_termination());
    eth_axis_tx #(.DATA_WIDTH(64)) u_eth_tx (
        .clk(clk_156m), .rst(rst_156m),
        .s_eth_hdr_valid(tx_eth_hdr_valid), .s_eth_hdr_ready(tx_eth_hdr_ready),
        .s_eth_dest_mac(tx_eth_dest_mac), .s_eth_src_mac(tx_eth_src_mac), .s_eth_type(tx_eth_type),
        .s_eth_payload_axis_tdata(tx_eth_tdata), .s_eth_payload_axis_tkeep(tx_eth_tkeep),
        .s_eth_payload_axis_tvalid(tx_eth_tvalid), .s_eth_payload_axis_tready(tx_eth_tready),
        .s_eth_payload_axis_tlast(tx_eth_tlast), .s_eth_payload_axis_tuser(tx_eth_tuser),
        .m_axis_tdata(tx_axis_tdata), .m_axis_tkeep(tx_axis_tkeep), .m_axis_tvalid(tx_axis_tvalid),
        .m_axis_tready(tx_axis_tready), .m_axis_tlast(tx_axis_tlast), .m_axis_tuser(tx_axis_tuser),
        .busy());

    // ---- IP / UDP / ARP ----
    wire [31:0] local_ip = {8'd169, 8'd254, 8'd241, 8'd2};
    wire rx_udp_hdr_valid, rx_udp_hdr_ready, tx_udp_hdr_valid, tx_udp_hdr_ready;
    wire [31:0] rx_udp_src_ip, tx_udp_dst_ip;
    wire [15:0] rx_udp_src_port, rx_udp_dst_port, tx_udp_src_port, tx_udp_dst_port;
    wire [63:0] rx_udp_tdata, tx_udp_tdata;
    wire [7:0]  rx_udp_tkeep, tx_udp_tkeep;
    wire rx_udp_tvalid, rx_udp_tready, rx_udp_tlast, rx_udp_tuser;
    wire tx_udp_tvalid, tx_udp_tready, tx_udp_tlast;
    udp_complete_64 #(
        .UDP_CHECKSUM_GEN_ENABLE(1), .UDP_CHECKSUM_PAYLOAD_FIFO_DEPTH(16384), .UDP_CHECKSUM_HEADER_FIFO_DEPTH(16)
    ) u_udp_64 (
        .clk(clk_156m), .rst(rst_156m),
        .s_eth_hdr_valid(rx_eth_hdr_valid), .s_eth_hdr_ready(rx_eth_hdr_ready),
        .s_eth_dest_mac(rx_eth_dest_mac), .s_eth_src_mac(rx_eth_src_mac), .s_eth_type(rx_eth_type),
        .s_eth_payload_axis_tdata(rx_eth_tdata), .s_eth_payload_axis_tkeep(rx_eth_tkeep),
        .s_eth_payload_axis_tvalid(rx_eth_tvalid), .s_eth_payload_axis_tready(rx_eth_tready),
        .s_eth_payload_axis_tlast(rx_eth_tlast), .s_eth_payload_axis_tuser(rx_eth_tuser),
        .m_eth_hdr_valid(tx_eth_hdr_valid), .m_eth_hdr_ready(tx_eth_hdr_ready),
        .m_eth_dest_mac(tx_eth_dest_mac), .m_eth_src_mac(tx_eth_src_mac), .m_eth_type(tx_eth_type),
        .m_eth_payload_axis_tdata(tx_eth_tdata), .m_eth_payload_axis_tkeep(tx_eth_tkeep),
        .m_eth_payload_axis_tvalid(tx_eth_tvalid), .m_eth_payload_axis_tready(tx_eth_tready),
        .m_eth_payload_axis_tlast(tx_eth_tlast), .m_eth_payload_axis_tuser(tx_eth_tuser),
        .s_ip_hdr_valid(1'b0), .s_ip_hdr_ready(), .s_ip_dscp(6'd0), .s_ip_ecn(2'd0), .s_ip_length(16'd0),
        .s_ip_ttl(8'd0), .s_ip_protocol(8'd0), .s_ip_source_ip(32'd0), .s_ip_dest_ip(32'd0),
        .s_ip_payload_axis_tdata(64'd0), .s_ip_payload_axis_tkeep(8'd0), .s_ip_payload_axis_tvalid(1'b0),
        .s_ip_payload_axis_tready(), .s_ip_payload_axis_tlast(1'b0), .s_ip_payload_axis_tuser(1'b0),
        .m_ip_hdr_valid(), .m_ip_hdr_ready(1'b1), .m_ip_eth_dest_mac(), .m_ip_eth_src_mac(), .m_ip_eth_type(),
        .m_ip_version(), .m_ip_ihl(), .m_ip_dscp(), .m_ip_ecn(), .m_ip_length(), .m_ip_identification(),
        .m_ip_flags(), .m_ip_fragment_offset(), .m_ip_ttl(), .m_ip_protocol(), .m_ip_header_checksum(),
        .m_ip_source_ip(), .m_ip_dest_ip(), .m_ip_payload_axis_tdata(), .m_ip_payload_axis_tkeep(),
        .m_ip_payload_axis_tvalid(), .m_ip_payload_axis_tready(1'b1), .m_ip_payload_axis_tlast(),
        .m_ip_payload_axis_tuser(),
        .s_udp_hdr_valid(tx_udp_hdr_valid), .s_udp_hdr_ready(tx_udp_hdr_ready), .s_udp_ip_dscp(6'd0),
        .s_udp_ip_ecn(2'd0), .s_udp_ip_ttl(8'd64), .s_udp_ip_source_ip(local_ip), .s_udp_ip_dest_ip(tx_udp_dst_ip),
        .s_udp_source_port(tx_udp_src_port), .s_udp_dest_port(tx_udp_dst_port), .s_udp_length(16'd0),
        .s_udp_checksum(16'd0),
        .s_udp_payload_axis_tdata(tx_udp_tdata), .s_udp_payload_axis_tkeep(tx_udp_tkeep),
        .s_udp_payload_axis_tvalid(tx_udp_tvalid), .s_udp_payload_axis_tready(tx_udp_tready),
        .s_udp_payload_axis_tlast(tx_udp_tlast), .s_udp_payload_axis_tuser(1'b0),
        .m_udp_hdr_valid(rx_udp_hdr_valid), .m_udp_hdr_ready(rx_udp_hdr_ready), .m_udp_eth_dest_mac(),
        .m_udp_eth_src_mac(), .m_udp_eth_type(), .m_udp_ip_version(), .m_udp_ip_ihl(), .m_udp_ip_dscp(),
        .m_udp_ip_ecn(), .m_udp_ip_length(), .m_udp_ip_identification(), .m_udp_ip_flags(),
        .m_udp_ip_fragment_offset(), .m_udp_ip_ttl(), .m_udp_ip_protocol(), .m_udp_ip_header_checksum(),
        .m_udp_ip_source_ip(rx_udp_src_ip), .m_udp_ip_dest_ip(), .m_udp_source_port(rx_udp_src_port),
        .m_udp_dest_port(rx_udp_dst_port), .m_udp_length(), .m_udp_checksum(),
        .m_udp_payload_axis_tdata(rx_udp_tdata), .m_udp_payload_axis_tkeep(rx_udp_tkeep),
        .m_udp_payload_axis_tvalid(rx_udp_tvalid), .m_udp_payload_axis_tready(rx_udp_tready),
        .m_udp_payload_axis_tlast(rx_udp_tlast), .m_udp_payload_axis_tuser(rx_udp_tuser),
        .ip_rx_busy(), .ip_tx_busy(), .udp_rx_busy(), .udp_tx_busy(),
        .ip_rx_error_header_early_termination(), .ip_rx_error_payload_early_termination(),
        .ip_rx_error_invalid_header(), .ip_rx_error_invalid_checksum(),
        .ip_tx_error_payload_early_termination(), .ip_tx_error_arp_failed(),
        .udp_rx_error_header_early_termination(), .udp_rx_error_payload_early_termination(),
        .udp_tx_error_payload_early_termination(),
        .local_mac(48'h02_00_00_00_55_A0), .local_ip(local_ip), .gateway_ip({8'd169, 8'd254, 8'd241, 8'd1}),
        .subnet_mask({8'd255, 8'd255, 8'd0, 8'd0}), .clear_arp_cache(1'b0));
    // ---- the mailbox ----
    ssa_net_mbox #(.IMAGE_ID(IMAGE_ID), .L(L), .M(M), .N(N)) u_mbox (
        .nclk(clk_156m), .nrst(rst_156m),
        .rx_hdr_valid(rx_udp_hdr_valid), .rx_hdr_ready(rx_udp_hdr_ready), .rx_src_ip(rx_udp_src_ip),
        .rx_src_port(rx_udp_src_port), .rx_dst_port(rx_udp_dst_port),
        .rx_tdata(rx_udp_tdata), .rx_tvalid(rx_udp_tvalid), .rx_tready(rx_udp_tready), .rx_tlast(rx_udp_tlast),
        .tx_hdr_valid(tx_udp_hdr_valid), .tx_hdr_ready(tx_udp_hdr_ready), .tx_dst_ip(tx_udp_dst_ip),
        .tx_src_port(tx_udp_src_port), .tx_dst_port(tx_udp_dst_port),
        .tx_tdata(tx_udp_tdata), .tx_tkeep(tx_udp_tkeep), .tx_tvalid(tx_udp_tvalid), .tx_tready(tx_udp_tready),
        .tx_tlast(tx_udp_tlast),
        .clk, .mb_we, .mb_re, .mb_addr, .mb_wdata, .mb_rdata, .mb_rvalid, .n_req());

    // LEDs: [0] MMCM, [1] Si5324 programmed (no NACK), [2] GT PLL + reset FSMs, [3] 10G link up
    assign led = {rx_status & rx_block_lock, qpll_lock & tx_fsm_done & rx_fsm_done, si_done & !nack, mmcm_locked};
endmodule
