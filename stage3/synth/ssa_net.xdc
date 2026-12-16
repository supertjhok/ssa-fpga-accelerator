# 10G images (ssa_zc706_net_top): the pins of FDFD_PE's zc706 10G designs
# (boards/zc706/constraints/zc706_10g_echo.xdc), less the push-button.

# 200 MHz LVDS system clock (bank 34): the network MMCM's input
set_property -dict {PACKAGE_PIN H9 IOSTANDARD LVDS} [get_ports clk_200mhz_p]
set_property -dict {PACKAGE_PIN G9 IOSTANDARD LVDS} [get_ports clk_200mhz_n]
create_clock -period 5.000 -name sysclk_200m [get_ports clk_200mhz_p]

# GPIO LEDs: [0] MMCM, [1] Si5324 programmed, [2] GT ready, [3] 10G link up
set_property -dict {PACKAGE_PIN Y21 IOSTANDARD LVCMOS25} [get_ports {led[0]}]
set_property -dict {PACKAGE_PIN G2  IOSTANDARD LVCMOS15} [get_ports {led[1]}]
set_property -dict {PACKAGE_PIN W21 IOSTANDARD LVCMOS25} [get_ports {led[2]}]
set_property -dict {PACKAGE_PIN A17 IOSTANDARD LVCMOS15} [get_ports {led[3]}]
set_false_path -to [get_ports {led[*]}]

# I2C (PCA9548 U65 ch 4 -> Si5324 U60) and the Si5324 reset
set_property -dict {PACKAGE_PIN AJ14 IOSTANDARD LVCMOS25 PULLUP TRUE} [get_ports i2c_scl]
set_property -dict {PACKAGE_PIN AJ18 IOSTANDARD LVCMOS25 PULLUP TRUE} [get_ports i2c_sda]
set_property -dict {PACKAGE_PIN W23  IOSTANDARD LVCMOS25} [get_ports si5324_rst_n]
set_false_path -to [get_ports {i2c_scl i2c_sda si5324_rst_n}]
set_false_path -from [get_ports {i2c_scl i2c_sda}]

# SFP+ cage P2: TX disable, GTX X0Y10, Si5324 156.25 MHz on bank 110 MGTREFCLK1
set_property -dict {PACKAGE_PIN AA18 IOSTANDARD LVCMOS25} [get_ports sfp_tx_disable]
set_false_path -to [get_ports sfp_tx_disable]
set_property PACKAGE_PIN AC8 [get_ports sfp_refclk_p]
set_property PACKAGE_PIN AC7 [get_ports sfp_refclk_n]
create_clock -period 6.400 -name si5324_refclk_156m [get_ports sfp_refclk_p]
set_property PACKAGE_PIN W4 [get_ports sfp_tx_p]
set_property PACKAGE_PIN W3 [get_ports sfp_tx_n]
set_property PACKAGE_PIN Y6 [get_ports sfp_rx_p]
set_property PACKAGE_PIN Y5 [get_ports sfp_rx_n]
