# Generate ZC706 10GBASE-R GTX wizard core on GTXE2_CHANNEL_X0Y10 (SFP+ cage P2).
# Shared logic is excluded (gt0_usesharedlogic=0) so top-level RTL owns IBUFDS_GTE2
# on AC8/AC7 (Bank 110 MGTREFCLK1) and routes it via GTSOUTHREFCLK1 into Bank 111
# GTXE2_COMMON_X0Y2 (QPLLREFCLKSEL = 3'b110).
proc create_zc706_gtx_10g {} {
    create_ip -name gtwizard -vendor xilinx.com -library ip -module_name zc706_gtx_10g
    set ip [get_ips zc706_gtx_10g]
    set_property -dict [list \
        CONFIG.identical_protocol_file {10GBASE-R} \
        CONFIG.gt0_val {false} \
        CONFIG.gt10_val {true} \
        CONFIG.gt10_val_tx_refclk {REFCLK1_Q1} \
        CONFIG.gt10_val_rx_refclk {REFCLK1_Q1} \
        CONFIG.gt0_val_protocol_file {10GBASE-R} \
        CONFIG.gt0_val_tx_line_rate {10.3125} \
        CONFIG.gt0_val_rx_line_rate {10.3125} \
        CONFIG.gt0_val_tx_reference_clock {156.250} \
        CONFIG.gt0_val_rx_reference_clock {156.250} \
        CONFIG.gt0_val_tx_data_width {64} \
        CONFIG.gt0_val_rx_data_width {64} \
        CONFIG.gt0_val_tx_int_datawidth {32} \
        CONFIG.gt0_val_rx_int_datawidth {32} \
        CONFIG.gt0_val_encoding {64B/66B_with_Ext_Seq_Ctr} \
        CONFIG.gt0_val_decoding {64B/66B} \
        CONFIG.gt0_val_txbuf_en {true} \
        CONFIG.gt0_val_rxbuf_en {true} \
        CONFIG.gt0_val_txusrclk {TXOUTCLK} \
        CONFIG.gt0_val_rxusrclk {RXOUTCLK} \
        CONFIG.gt0_val_drp {true} \
        CONFIG.gt0_val_drp_clock {125} \
        CONFIG.gt0_usesharedlogic {0} \
        CONFIG.gt_val_tx_pll {QPLL} \
        CONFIG.gt_val_rx_pll {QPLL} \
    ] $ip
    set_property GENERATE_SYNTH_CHECKPOINT false [get_files zc706_gtx_10g.xci]
    generate_target all $ip
}
