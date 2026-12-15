# Build the ZC706 board image: block design ssa_ps (Zynq PS, ZC706 preset, ARM 800 MHz,
# FCLK_CLK0 200 MHz, M_AXI_GP0 -> AXI4-Lite port m_axil at 0x4000_0000; AXI4 slave port s_dma
# (64-bit, write only) -> interconnect (AXI4 to AXI3) -> S_AXI_HP0 -> PS DDR), the lane array
# (stage2/rtl) behind stage3/rtl/ssa_axil.sv, placed and routed; writes the bitstream and the
# block design's ps7_init.tcl (it sets FCLK_CLK0 when the board is initialised over JTAG). ARM
# programs are built against a PS-only platform, as FDFD_PE's are (stage3/arm).
#
# Usage, from a build directory holding lane_model_pkg.sv (gen_model.py --configurable M N):
#   vivado -mode batch -source <path>/build_image.tcl -tclargs <lanes> [<bp>]

set lanes [lindex $argv 0]
set bp    [lindex $argv 1]
if {$bp == ""} { set bp 2 }
set here  [file dirname [file normalize [info script]]]
set s2    [file normalize $here/../../stage2/rtl]
set s3    [file normalize $here/../rtl]
file mkdir reports

create_project -force -in_memory img -part xc7z045ffg900-2
set_property board_part xilinx.com:zc706:part0:1.4 [current_project]

# ---- block design ---------------------------------------------------------------------------------
create_bd_design -dir ./bd ssa_ps
set ps [create_bd_cell -type ip -vlnv xilinx.com:ip:processing_system7 ps7]
apply_bd_automation -rule xilinx.com:bd_rule:processing_system7 \
    -config {make_external "FIXED_IO, DDR" apply_board_preset "1" Master "Disable" Slave "Disable"} $ps
set_property -dict [list \
    CONFIG.PCW_APU_PERIPHERAL_FREQMHZ {800} \
    CONFIG.PCW_USE_M_AXI_GP0 {1} \
    CONFIG.PCW_USE_S_AXI_HP0 {1} \
    CONFIG.PCW_S_AXI_HP0_DATA_WIDTH {64} \
    CONFIG.PCW_EN_CLK0_PORT {1} \
    CONFIG.PCW_EN_RST0_PORT {1} \
    CONFIG.PCW_FPGA0_PERIPHERAL_FREQMHZ {200} \
] $ps
set rst [create_bd_cell -type ip -vlnv xilinx.com:ip:proc_sys_reset rst]
set ic  [create_bd_cell -type ip -vlnv xilinx.com:ip:axi_interconnect ic]
set_property -dict [list CONFIG.NUM_SI {1} CONFIG.NUM_MI {1}] $ic
set m [create_bd_intf_port -mode Master -vlnv xilinx.com:interface:aximm_rtl:1.0 m_axil]
set_property -dict [list CONFIG.PROTOCOL {AXI4LITE} CONFIG.DATA_WIDTH {32} CONFIG.ADDR_WIDTH {32}] $m
connect_bd_intf_net [get_bd_intf_pins ps7/M_AXI_GP0] [get_bd_intf_pins ic/S00_AXI]
connect_bd_intf_net [get_bd_intf_pins ic/M00_AXI] $m
# record DMA: the PL's AXI4 write master into PS DDR
set ic2 [create_bd_cell -type ip -vlnv xilinx.com:ip:axi_interconnect ic2]
set_property -dict [list CONFIG.NUM_SI {1} CONFIG.NUM_MI {1}] $ic2
set sd [create_bd_intf_port -mode Slave -vlnv xilinx.com:interface:aximm_rtl:1.0 s_dma]
set_property -dict [list CONFIG.PROTOCOL {AXI4} CONFIG.DATA_WIDTH {64} CONFIG.ADDR_WIDTH {32} \
    CONFIG.ID_WIDTH {0} CONFIG.READ_WRITE_MODE {WRITE_ONLY} CONFIG.HAS_LOCK {0} CONFIG.HAS_QOS {0} \
    CONFIG.HAS_REGION {0} CONFIG.HAS_CACHE {1} CONFIG.HAS_PROT {1} CONFIG.HAS_BURST {1} \
    CONFIG.HAS_BRESP {1} CONFIG.HAS_WSTRB {1} CONFIG.MAX_BURST_LENGTH {16} \
    CONFIG.NUM_WRITE_OUTSTANDING {8} CONFIG.NUM_READ_OUTSTANDING {1}] $sd
connect_bd_intf_net $sd [get_bd_intf_pins ic2/S00_AXI]
connect_bd_intf_net [get_bd_intf_pins ic2/M00_AXI] [get_bd_intf_pins ps7/S_AXI_HP0]
set clk [get_bd_pins ps7/FCLK_CLK0]
foreach p {ps7/M_AXI_GP0_ACLK ps7/S_AXI_HP0_ACLK rst/slowest_sync_clk ic/ACLK ic/S00_ACLK ic/M00_ACLK
           ic2/ACLK ic2/S00_ACLK ic2/M00_ACLK} {
    connect_bd_net $clk [get_bd_pins $p]
}
connect_bd_net [get_bd_pins ps7/FCLK_RESET0_N] [get_bd_pins rst/ext_reset_in]
connect_bd_net [get_bd_pins rst/interconnect_aresetn] [get_bd_pins ic/ARESETN] [get_bd_pins ic2/ARESETN]
connect_bd_net [get_bd_pins rst/peripheral_aresetn] [get_bd_pins ic/S00_ARESETN] [get_bd_pins ic/M00_ARESETN] \
    [get_bd_pins ic2/S00_ARESETN] [get_bd_pins ic2/M00_ARESETN]
set pclk [create_bd_port -dir O -type clk pl_clk]
connect_bd_net $clk $pclk
set prst [create_bd_port -dir O -type rst pl_aresetn]
connect_bd_net [get_bd_pins rst/peripheral_aresetn] $prst
set_property CONFIG.ASSOCIATED_BUSIF {m_axil:s_dma} $pclk
set_property CONFIG.ASSOCIATED_RESET {pl_aresetn} $pclk
set_property CONFIG.FREQ_HZ [get_property CONFIG.FREQ_HZ $clk] $pclk
assign_bd_address
set seg [get_bd_addr_segs -of_objects [get_bd_addr_spaces ps7/Data]]
set_property offset 0x40000000 $seg
set_property range 64K $seg
foreach dseg [get_bd_addr_segs -of_objects [get_bd_addr_spaces s_dma]] {
    puts "SSA_DMA_SEG [get_property NAME $dseg] [get_property OFFSET $dseg] [get_property RANGE $dseg]"
}
validate_bd_design
save_bd_design
puts "SSA_PS_ADDR [get_property OFFSET $seg] [get_property RANGE $seg] FCLK0 [get_property CONFIG.PCW_ACT_FPGA0_PERIPHERAL_FREQMHZ $ps]"
set bd [get_files ssa_ps.bd]
set_property synth_checkpoint_mode None $bd
generate_target all $bd
read_verilog [make_wrapper -files $bd -top]
file copy -force [lindex [glob ./bd/ssa_ps/ip/*ps7*/ps7_init.tcl] 0] ./ssa_zc706_ps7_init.tcl
if {[info exists ::env(SSA_BD_ONLY)]} { puts "BD_ONLY done"; exit }

# ---- RTL ------------------------------------------------------------------------------------------
read_verilog -sv lane_model_pkg.sv
foreach f {ssa_regs.sv ssa_common.sv lane_a.sv lane_slice.sv rec_dma.sv ssa_top.sv} { read_verilog -sv $s2/$f }
foreach f {ssa_axil.sv ssa_zc706_top.sv} { read_verilog -sv $s3/$f }

synth_design -top ssa_zc706_top -part xc7z045ffg900-2 -flatten_hierarchy rebuilt -retiming \
    -generic L=$lanes -generic BP=$bp
source [file join [file dirname [file normalize [info script]]] ../../stage2/check_ram_we.tcl]
report_utilization -file reports/util_synth.txt
opt_design
place_design
phys_opt_design
route_design
report_utilization -file reports/util_impl.txt
report_utilization -hierarchical -hierarchical_depth 3 -file reports/util_impl_hier.txt
report_timing_summary -max_paths 20 -file reports/timing_impl.txt
report_timing -max_paths 300 -nworst 1 -unique_pins -file reports/paths_impl.txt
report_power -file reports/power_impl.txt
write_checkpoint -force image_routed.dcp
set wns [get_property SLACK [get_timing_paths -max_paths 1 -nworst 1 -setup]]
set whs [get_property SLACK [get_timing_paths -max_paths 1 -nworst 1 -hold]]
puts "RESULT lanes=$lanes bp=$bp wns=$wns whs=$whs"
if {$wns >= 0 && $whs >= 0} {
    write_bitstream -force ssa_zc706.bit
    puts "IMAGE ssa_zc706.bit"
} else {
    puts "IMAGE none: timing not met"
}
