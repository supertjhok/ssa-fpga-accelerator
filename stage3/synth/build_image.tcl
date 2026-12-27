# Build the ZC706 board image: block design ssa_ps (Zynq PS, ZC706 preset, ARM 800 MHz,
# FCLK_CLK0 200 MHz or 166.67 MHz for v28-v30, M_AXI_GP0 -> AXI4-Lite port m_axil at 0x4000_0000; AXI4 slave port s_dma
# (64-bit, read/write on v14) -> interconnect (AXI4 to AXI3) -> S_AXI_HP0 -> PS DDR), the lane array
# (stage2/rtl) behind stage3/rtl/ssa_axil.sv, placed and routed; writes the bitstream and the
# block design's ps7_init.tcl (it sets FCLK_CLK0 when the board is initialised over JTAG). ARM
# programs are built against a PS-only platform, as FDFD_PE's are (stage3/arm).
#
# Usage, from a build directory holding lane_model_pkg.sv (gen_model.py --configurable M N):
#   vivado -mode batch -source <path>/build_image.tcl -tclargs <lanes> [<bp> [<net> <M> [<vxmask>]]]
# net = 1 adds 10G Ethernet (ssa_zc706_net_top: SFP+ P2, UDP mailbox at 0x4004_0000); it needs the
# environment variable SSA_VETH (verilog-ethernet, commit 77320a9). The PHY wrapper, gearbox shim, Si5324
# start-up, GTX wizard script and memory controller set-up are in stage3/net10g. M is the lane's
# reaction count (16, 24 or 32), reported by the image over UDP. vxmask (decimal or 0x..): the lanes built
# as voxel-slot lanes (lane_a + the diffusion unit; docs/voxel_lane.md); GEOM2 bits 31:16 report it.

# Sixth argument 1 selects a resident W7 array, 2 the DDR selector, 3 DDR proposals, 4 autonomous repair, 5 HP0, 6 PL DDR3, 7 pipelined PL DDR3, 8 continuous issue, 9 overlapped cold searches with repair spill, 10 concurrent repair prefetch, 11 paired cold selection, 12 four-way cold selection, 13 pipelined repair and eight-way cold selection, 14 two-clock repair with stall counters, 15 32-token repair prefetch, 16 compact records and grouped selection, 17 fault capture and gated memories, 18 full 12-bit species, 19 sparse bounds, 20 overlapped repair with per-block counters, 21 parallel repair with exact zero bypass, 22 thinning, 23 addressed PL DDR writes, 24 incremental selector and population restoration, 25 speculative draw forwarding and early repair reads.
# Seventh argument 1 enables pairwise descriptor and dependency sharing on W7 x5.
# Eighth argument 1 enables autonomous service on the paired five-lane array.
# Ninth argument: rate tables per direct lane (docs/rational_lane.md); the image is then revision 5.
set design_b [lindex $argv 5]
if {$design_b eq ""} {set design_b 0}
if {$design_b ni {0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25}} {error "Unknown W7 architecture"}
set share_tables [expr {[lindex $argv 6] eq "1"}]
set auto_service [expr {[lindex $argv 7] eq "1"}]
set lanes [lindex $argv 0]
set bp    [lindex $argv 1]
if {$bp == ""} { set bp 2 }
set use_net [lindex $argv 2]
if {$use_net == ""} { set use_net 0 }
set mm    [lindex $argv 3]
if {$mm == ""} { set mm 16 }
set vxmask [lindex $argv 4]
if {$vxmask == ""} { set vxmask 0 }
set vxmask [expr {$vxmask}]
set nn 16
if {$design_b >= 2} {
    if {!$use_net || $lanes != 1 || $vxmask || $mm != ($design_b>=9 ? 61440 : $design_b>=7 ? 40960 : 32768) || $share_tables} { error "Paged W7 needs -tclargs 1 2 1 32768 0 2, 3, 4, 5 or 6, or 1 2 1 40960 0 7 or 8, or 1 2 1 61440 0 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24 or 25" }
    set nn [expr {$design_b>=18 ? 4096 : 2048}]
} elseif {$design_b} {
    if {!$use_net || $lanes ni {1 4 5} || $vxmask || $mm != 4096} { error "W7 requires -tclargs <1,4,5> 2 1 4096 0 1" }
    set nn 512
}
# Revision 3 direct lanes add ramp thinning and count-triggered pauses.
set revision [expr {$vxmask ? 2 : 3}]
set tables [lindex $argv 8]
if {$tables eq ""} {set tables 0}
if {$tables} {
    if {!$use_net || $design_b || $vxmask} { error "Rate tables need direct lanes and the 10G top" }
    set revision 5
}
set image_id [format "32'h55A%d%02X%02X" $revision $lanes $mm]
if {$design_b} { set image_id "32'h55B30101" }
if {$design_b == 2} { set image_id "32'h55B70101" }
if {$design_b == 14} { set image_id "32'h55C30101" }
if {$design_b == 25} { set image_id "32'h55CE0101" }
if {$design_b == 24} { set image_id "32'h55CD0101" }
if {$design_b == 23} { set image_id "32'h55CC0101" }
if {$design_b == 22} { set image_id "32'h55CB0101" }
if {$design_b == 21} { set image_id "32'h55CA0101" }
if {$design_b == 20} { set image_id "32'h55C90101" }
if {$design_b == 19} { set image_id "32'h55C80101" }
if {$design_b == 18} { set image_id "32'h55C70101" }
if {$design_b == 17} { set image_id "32'h55C60101" }
if {$design_b == 16} { set image_id "32'h55C50101" }
if {$design_b == 15} { set image_id "32'h55C40101" }
if {$design_b == 13} { set image_id "32'h55C20101" }
if {$design_b == 12} { set image_id "32'h55C10101" }
if {$design_b == 11} { set image_id "32'h55C00101" }
if {$design_b == 10} { set image_id "32'h55BF0101" }
if {$design_b == 9} { set image_id "32'h55BE0101" }
if {$design_b == 8} { set image_id "32'h55BD0101" }
if {$design_b == 7} { set image_id "32'h55BC0101" }
if {$design_b == 6} { set image_id "32'h55BB0101" }
if {$design_b == 5} { set image_id "32'h55BA0101" }
if {$design_b == 4} { set image_id "32'h55B90101" }
if {$design_b == 3} { set image_id "32'h55B80101" }
if {$design_b && $lanes == 4} { set image_id "32'h55B40401" }
if {$share_tables && (!$design_b || $lanes != 5)} { error "Shared tables require W7 with five lanes" }
if {$design_b && $lanes == 5} {
    set image_id [expr {$share_tables ? "32'h55B50502" : "32'h55B50501"}]
}
if {$auto_service} {
    if {!$share_tables} { error "Autonomous service requires paired W7 tables" }
    set image_id "32'h55B60501"
}
if {$use_net} {
    if {![info exists ::env(SSA_VETH)]} { error "net images need the environment variable SSA_VETH" }
    set veth [file normalize $::env(SSA_VETH)]
}
set here  [file dirname [file normalize [info script]]]
set net10 [file normalize $here/../net10g]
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
    CONFIG.PCW_FPGA0_PERIPHERAL_FREQMHZ [expr {$design_b >= 19 ? 166.666667 : 200}] \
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
if {$design_b >= 5} { set_property -dict [list CONFIG.READ_WRITE_MODE READ_WRITE CONFIG.HAS_RRESP 1] $sd }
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
set_property range [expr {$use_net ? "512K" : "64K"}] $seg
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
if {$design_b == 2} { read_verilog -sv $s2/lane_b_paged.sv }
if {$design_b >= 5} { read_verilog -sv $s2/lane_b_ddr_hp.sv }
if {$design_b >= 4} { read_verilog -sv $s2/lane_b_ddr_repair.sv }
if {$design_b >= 22} { read_verilog -sv $s2/lane_b_thinning.sv }
if {$design_b >= 3} { read_verilog -sv $s2/lane_b_ddr.sv }
if {$design_b} {
    foreach f {ssa_common.sv lane_b_select.sv lane_b_counts.sv lane_b_rate.sv lane_b_service.sv lane_b.sv lane_b_array.sv} {
        read_verilog -sv $s2/$f
    }
} else {
    foreach f {ssa_regs.sv ssa_common.sv diffuse_pkg.sv rate_table.sv lane_a.sv diffuse_unit.sv voxel_lane.sv lane_slice.sv rec_dma.sv ssa_top.sv} {
        read_verilog -sv $s2/$f
    }
}
foreach f {ssa_axil.sv ssa_zc706_top.sv} { read_verilog -sv $s3/$f }
if {$use_net} {
    if {$design_b >= 6} {
        source $net10/synth/zc706_mig.tcl
        # the board's memory settings come with Vivado
        create_zc706_mig [file normalize $::env(XILINX_VIVADO)/data/xhub/boards/XilinxBoardStore/boards/Xilinx/zc706/1.5/mig.prj]
        set_property verilog_define SSA_MIG [current_fileset]
        read_verilog -sv $net10/rtl/zc706_ddr_recal.sv
        read_verilog -sv $s3/ssa_mig_bridge.sv
    }
    source $net10/synth/zc706_gtx_10g.tcl
    create_zc706_gtx_10g
    foreach f {rtl/i2c_master.v rtl/zc706_si5324_init.v} { read_verilog $net10/$f }
    foreach f {rtl/zc706_10g_gearbox_shim.sv rtl/zc706_10g_phy_wrapper.sv} { read_verilog -sv $net10/$f }
    foreach f {
        rtl/eth_mac_10g_fifo.v rtl/eth_mac_10g.v rtl/axis_xgmii_rx_64.v rtl/axis_xgmii_tx_64.v
        rtl/eth_phy_10g.v rtl/eth_phy_10g_rx.v rtl/eth_phy_10g_rx_if.v rtl/eth_phy_10g_rx_frame_sync.v
        rtl/eth_phy_10g_rx_ber_mon.v rtl/eth_phy_10g_rx_watchdog.v rtl/eth_phy_10g_tx.v rtl/eth_phy_10g_tx_if.v
        rtl/xgmii_baser_dec_64.v rtl/xgmii_baser_enc_64.v rtl/lfsr.v rtl/eth_axis_rx.v rtl/eth_axis_tx.v
        rtl/udp_complete_64.v rtl/udp_checksum_gen_64.v rtl/udp_64.v rtl/udp_ip_rx_64.v rtl/udp_ip_tx_64.v
        rtl/ip_complete_64.v rtl/ip_64.v rtl/ip_eth_rx_64.v rtl/ip_eth_tx_64.v rtl/ip_arb_mux.v rtl/arp.v
        rtl/arp_cache.v rtl/arp_eth_rx.v rtl/arp_eth_tx.v rtl/eth_arb_mux.v lib/axis/rtl/arbiter.v
        lib/axis/rtl/priority_encoder.v lib/axis/rtl/axis_fifo.v lib/axis/rtl/axis_async_fifo.v
        lib/axis/rtl/axis_async_fifo_adapter.v lib/axis/rtl/axis_adapter.v lib/axis/rtl/sync_reset.v
    } { read_verilog $veth/$f }
    foreach f {ssa_net_mbox.sv ssa_net.sv ssa_zc706_net_top.sv} { read_verilog -sv $s3/$f }
    if {$design_b < 6} { read_xdc $here/ssa_net_clock.xdc }
    read_xdc $here/ssa_net.xdc
    synth_design -top ssa_zc706_net_top -part xc7z045ffg900-2 -flatten_hierarchy rebuilt -retiming \
        -generic L=$lanes -generic BP=$bp -generic IMAGE_ID=$image_id -generic MM=$mm -generic NN=$nn -generic VXMASK=$vxmask -generic DESIGN_B=$design_b -generic SHARE_TABLES=$share_tables -generic NFT=$tables
    foreach f {syn/vivado/eth_mac_fifo.tcl lib/axis/syn/vivado/axis_async_fifo.tcl lib/axis/syn/vivado/sync_reset.tcl} {
        source $veth/$f
    }
    proc mmcm_clk {pat} { get_clocks -of_objects [get_pins -hier -filter "NAME =~ $pat"] }
    if {$design_b >= 6} {
        # The MIG XDC owns the LVDS input. Bank 34 shares the DCI
        # reference on bank 33, as in FDFD_PE_ZC706.
        set_property DCI_CASCADE {34} [get_iobanks 33]
        set ui [get_clocks -of_objects [get_pins u_mig/ui_clk]]
        create_clock -period 10.000 -name cfgmclk [get_pins -hierarchical -filter {NAME =~ *u_ddr_recal/u_startup/CFGMCLK}]
        set_clock_groups -asynchronous -group [get_clocks cfgmclk] -group $ui -group [get_clocks clk_fpga_0]
        set_property CLOCK_DEDICATED_ROUTE FALSE [get_pins u_net/u_sys_mmcm/CLKIN1]
    }
    set_clock_groups -asynchronous \
        -group [get_clocks clk_fpga_0] \
        -group [mmcm_clk */u_sys_mmcm/CLKOUT0] \
        -group [mmcm_clk */u_sys_mmcm/CLKOUT1] \
        -group [mmcm_clk */u_phy_wrap/u_tx_mmcm/CLKOUT0] \
        -group [mmcm_clk */u_phy_wrap/u_rx_mmcm/CLKOUT0]
} else {
    synth_design -top ssa_zc706_top -part xc7z045ffg900-2 -flatten_hierarchy rebuilt -retiming \
        -generic L=$lanes -generic BP=$bp -generic VXMASK=$vxmask
}
if {!$design_b} {
    source [file join [file dirname [file normalize [info script]]] ../../stage2/check_ram_we.tcl]
    source [file join [file dirname [file normalize [info script]]] ../../stage2/check_sampler_synth.tcl]
}
report_utilization -file reports/util_synth.txt
opt_design
if {$design_b >= 5} {
    if {$design_b >= 7} {
        write_checkpoint -force pipe_pre_cdc.dcp
        source $here/pipe_cdc.tcl
    }
    write_checkpoint -force hp_opt.dcp
}
if {$design_b >= 17} {
    # Restart from the same constrained netlist used for v26 on the board.
    # The temporary guard bands guide the placer/router only. Sign off
    # at the same FCLK0 period and uncertainty as the other releases.
    close_project
    open_checkpoint hp_opt.dcp
    set clk [get_clocks clk_fpga_0]
    set_clock_uncertainty -setup 0.220 $clk
    # Spread v30's dual rate pipelines and adjacent-write forwarding.
    # The default placer congested the southbound routing channels.
    if {$design_b >= 21} {
        place_design -directive AltSpreadLogic_high
    } else {
        place_design
    }
    phys_opt_design -directive AggressiveExplore
    write_checkpoint -force guard_placed.dcp
    set_clock_uncertainty -setup 0.075 $clk
    route_design -directive Explore
    set_clock_uncertainty -setup 0.000 $clk
    write_checkpoint -force guard_route.dcp
} else {
    if {$design_b >= 5} { set_clock_uncertainty -setup 0.150 [get_clocks clk_fpga_0] }
    place_design
    phys_opt_design
    if {$design_b >= 5} { set_clock_uncertainty -setup 0.000 [get_clocks clk_fpga_0] }
    route_design
}
# a routed design a little short of timing: post-route physical optimisation (images that meet timing
# skip it, so they build as before)
if {[get_property SLACK [get_timing_paths -max_paths 1 -nworst 1 -setup]] < 0} {
    phys_opt_design -directive AggressiveExplore
    puts "POST_ROUTE_PHYS_OPT wns=[get_property SLACK [get_timing_paths -max_paths 1 -nworst 1 -setup]]"
}
if {$design_b >= 19} {
    # The MAC and GT management clocks must survive the FCLK0 change.
    foreach {name target} {clk_fpga_0 6.000 clk_125m_raw 8.000 clk_156m_raw 6.400} {
        set actual [get_property PERIOD [get_clocks $name]]
        if {abs($actual-$target)>0.0001} {error "incorrect $name period $actual"}
    }
    report_clocks -file reports/clocks.txt
}
report_utilization -file reports/util_impl.txt
report_utilization -hierarchical -hierarchical_depth 3 -file reports/util_impl_hier.txt
report_timing_summary -max_paths 20 -file reports/timing_impl.txt
if {$design_b} {
    report_bus_skew -file reports/bus_skew.txt
    report_route_status -file reports/route_status.txt
}
report_timing -max_paths 300 -nworst 1 -unique_pins -file reports/paths_impl.txt
report_power -file reports/power_impl.txt
write_checkpoint -force image_routed.dcp
if {$design_b >= 2} {
    set paged_select [expr {$design_b >= 7 ? 5 : ($design_b >= 3 ? 4 : 1)}]
    source [file join [file dirname [file normalize [info script]]] ../../stage2/check_w7_ram.tcl]
} elseif {$design_b} {
    source [file join [file dirname [file normalize [info script]]] ../../stage2/check_w7_ram.tcl]
}
if {$design_b >= 6} {
    set dci [get_property DCI_CASCADE [get_iobanks 33]]
    puts "ZC706_DCI_CASCADE bank33=$dci"
    if {$dci ne "34"} { error "Missing bank 34 DCI reference" }
}
set wns [get_property SLACK [get_timing_paths -max_paths 1 -nworst 1 -setup]]
set whs [get_property SLACK [get_timing_paths -max_paths 1 -nworst 1 -hold]]
puts "RESULT lanes=$lanes bp=$bp net=$use_net image_id=$image_id vxmask=$vxmask wns=$wns whs=$whs"
if {$wns >= 0 && $whs >= 0} {
    write_bitstream -force ssa_zc706.bit
    set marker [open image_id.txt w]
    puts $marker [string range $image_id 4 end]
    close $marker
    puts "IMAGE ssa_zc706.bit"
} else {
    puts "IMAGE none: timing not met"
}
