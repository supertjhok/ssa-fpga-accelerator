# 200 MHz LVDS system clock (bank 34): the network MMCM's input
set_property -dict {PACKAGE_PIN H9 IOSTANDARD LVDS} [get_ports clk_200mhz_p]
set_property -dict {PACKAGE_PIN G9 IOSTANDARD LVDS} [get_ports clk_200mhz_n]
create_clock -period 5.000 -name sysclk_200m [get_ports clk_200mhz_p]
