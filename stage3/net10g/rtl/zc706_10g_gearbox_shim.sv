// 64b/66b 32/33 pause adapter between 7-series GTX (161.1328125 MHz) and
// verilog-ethernet eth_phy_10g (156.25 MHz average rate via BUFGCE).
module zc706_10g_gearbox_shim (
    input  wire        txusrclk2,
    input  wire        tx_rst,
    input  wire        phy_tx_clk,
    input  wire        phy_tx_rst,

    input  wire        rxusrclk2,
    input  wire        rx_rst,
    input  wire        phy_rx_clk,
    input  wire        phy_rx_rst,

    // Clock-enable outputs for parallel BUFGCEs driven by MMCM CLKOUT0
    output wire        tx_bufgce_ce,
    output wire        rx_bufgce_ce,

    // 7-series GTXE2 64-bit gearbox ports
    output wire [63:0] gt_txdata,
    output wire [1:0]  gt_txheader,
    output wire [6:0]  gt_txsequence,

    input  wire [63:0] gt_rxdata,
    input  wire [1:0]  gt_rxheader,
    input  wire        gt_rxdatavalid,
    output wire        gt_rxgearboxslip,

    // 64-bit XGMII interface on phy_tx_clk / phy_rx_clk
    input  wire [63:0] xgmii_txd,
    input  wire [7:0]  xgmii_txc,
    output wire [63:0] xgmii_rxd,
    output wire [7:0]  xgmii_rxc,

    // Link / PHY status
    output wire        rx_block_lock,
    output wire        rx_high_ber,
    output wire        rx_status
);
    // TX 32/33 sequence counter: TXSEQUENCE=32 is pause cycle in UG476
    // (64-bit external width, 32-bit internal width).
    reg [6:0] txseq_q = 7'd0;
    always @(posedge txusrclk2) begin
        if (tx_rst) begin
            txseq_q <= 7'd0;
        end else if (txseq_q == 7'd32) begin
            txseq_q <= 7'd0;
        end else begin
            txseq_q <= txseq_q + 7'd1;
        end
    end

    assign gt_txsequence = txseq_q;
    // Skip the rising edge right after txseq_q==32 transitions back to 0?
    // Wait: during [E_31, E_32), txseq_q==32 is on gt_txsequence and sampled by GTX at E_32.
    // Gating BUFGCE with tx_bufgce_ce = (txseq_q != 7'd32) skips phy_tx_clk edge E_32,
    // holding the word launched at E_31 steady across [E_31, E_33) for GTX sample at E_33 (txseq=0).
    assign tx_bufgce_ce = (txseq_q != 7'd32);

    // RX 1-stage fabric pipeline on rxusrclk2 + single-cycle bitslip edge detector
    reg [63:0] rxdata_q = 64'd0;
    reg [1:0]  rxheader_q = 2'd0;
    reg        rxvalid_q = 1'b0;
    always @(posedge rxusrclk2) begin
        if (rx_rst) begin
            rxdata_q   <= 64'd0;
            rxheader_q <= 2'd0;
            rxvalid_q  <= 1'b0;
        end else begin
            rxvalid_q <= gt_rxdatavalid;
            if (gt_rxdatavalid) begin
                rxdata_q   <= gt_rxdata;
                rxheader_q <= gt_rxheader;
            end
        end
    end
    assign rx_bufgce_ce = rxvalid_q;

    wire serdes_rx_bitslip;
    reg  bitslip_d1 = 1'b0;
    always @(posedge rxusrclk2) begin
        if (rx_rst) begin
            bitslip_d1 <= 1'b0;
        end else begin
            bitslip_d1 <= serdes_rx_bitslip;
        end
    end
    assign gt_rxgearboxslip = serdes_rx_bitslip && !bitslip_d1;

    wire [63:0] serdes_tx_data;
    wire [1:0]  serdes_tx_hdr;
    wire        serdes_rx_reset_req; // ignored (startup FSM holds stable link)

    assign gt_txdata   = serdes_tx_data;
    assign gt_txheader = serdes_tx_hdr;

    eth_phy_10g #(
        .DATA_WIDTH(64),
        .CTRL_WIDTH(8),
        .HDR_WIDTH(2),
        .BIT_REVERSE(1),
        .SCRAMBLER_DISABLE(0),
        .PRBS31_ENABLE(0),
        .TX_SERDES_PIPELINE(1),
        .RX_SERDES_PIPELINE(1),
        .BITSLIP_HIGH_CYCLES(1),
        .BITSLIP_LOW_CYCLES(8),
        .COUNT_125US(125000/6.4)
    ) u_phy_10g (
        .rx_clk(phy_rx_clk),
        .rx_rst(phy_rx_rst),
        .tx_clk(phy_tx_clk),
        .tx_rst(phy_tx_rst),
        .xgmii_txd(xgmii_txd),
        .xgmii_txc(xgmii_txc),
        .xgmii_rxd(xgmii_rxd),
        .xgmii_rxc(xgmii_rxc),
        .serdes_tx_data(serdes_tx_data),
        .serdes_tx_hdr(serdes_tx_hdr),
        .serdes_rx_data(rxdata_q),
        .serdes_rx_hdr(rxheader_q),
        .serdes_rx_bitslip(serdes_rx_bitslip),
        .serdes_rx_reset_req(serdes_rx_reset_req),
        .tx_bad_block(),
        .rx_error_count(),
        .rx_bad_block(),
        .rx_sequence_error(),
        .rx_block_lock(rx_block_lock),
        .rx_high_ber(rx_high_ber),
        .rx_status(rx_status),
        .cfg_tx_prbs31_enable(1'b0),
        .cfg_rx_prbs31_enable(1'b0)
    );
endmodule
