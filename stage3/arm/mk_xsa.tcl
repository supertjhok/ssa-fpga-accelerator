# PS-only ZC706 platform for the ARM runner (copied from FDFD_PE boards/zc706/arm/mk_xsa.tcl).
# Run in C:/temp/ssa_arm: vivado -mode batch -source mk_xsa.tcl  -> zc706_ps.xsa
create_project -force ps7 ./ps7 -part xc7z045ffg900-2
set_property board_part xilinx.com:zc706:part0:1.4 [current_project]
create_bd_design ps
set ps [create_bd_cell -type ip -vlnv xilinx.com:ip:processing_system7 ps7]
apply_bd_automation -rule xilinx.com:bd_rule:processing_system7 -config {make_external "FIXED_IO, DDR" apply_board_preset "1" Master "Disable" Slave "Disable"} $ps
set_property -dict [list CONFIG.PCW_USE_M_AXI_GP0 {0} CONFIG.PCW_APU_PERIPHERAL_FREQMHZ {800}] $ps
validate_bd_design
save_bd_design
generate_target all [get_files ps.bd]
make_wrapper -files [get_files ps.bd] -top
add_files -norecurse ./ps7/ps7.gen/sources_1/bd/ps/hdl/ps_wrapper.v
set_property top ps_wrapper [current_fileset]
write_hw_platform -fixed -force ./zc706_ps.xsa
puts "CPU freq: [get_property CONFIG.PCW_APU_PERIPHERAL_FREQMHZ $ps]  DDR: [get_property CONFIG.PCW_UIPARAM_DDR_FREQ_MHZ $ps]"
