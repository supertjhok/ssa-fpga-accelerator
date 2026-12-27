# Out-of-context synthesis, placement and routing of the multi-lane top (rtl/ssa_top.sv) on the
# ZC706 part: the whole lane array at once, to check timing at high utilisation.
#
# Usage (from a build directory holding the generated lane_model_pkg.sv):
#   vivado -mode batch -source <path>/synth_top.tcl -tclargs <period_ns> <lanes> [<bp>]

set period [lindex $argv 0]
set lanes  [lindex $argv 1]
set bp     [lindex $argv 2]
if {$bp == ""} { set bp 2 }
set here [file dirname [file normalize [info script]]]
set part xc7z045ffg900-2
file mkdir reports

read_verilog -sv lane_model_pkg.sv
foreach f {ssa_regs.sv ssa_common.sv diffuse_pkg.sv rate_table.sv lane_a.sv diffuse_unit.sv voxel_lane.sv lane_slice.sv rec_dma.sv ssa_top.sv} {
    read_verilog -sv $here/rtl/$f
}
set fx [open ooc.xdc w]
puts $fx "create_clock -name clk -period $period \[get_ports clk\]"
close $fx
read_xdc ooc.xdc

synth_design -top ssa_top -part $part -mode out_of_context -flatten_hierarchy rebuilt -retiming \
    -generic L=$lanes -generic BP=$bp
source [file join [file dirname [file normalize [info script]]] check_ram_we.tcl]
source [file join [file dirname [file normalize [info script]]] check_sampler_synth.tcl]
report_utilization -file reports/util_synth.txt
opt_design
place_design
phys_opt_design
route_design
report_utilization -file reports/util_impl.txt
report_utilization -hierarchical -hierarchical_depth 2 -file reports/util_impl_hier.txt
report_timing_summary -max_paths 20 -file reports/timing_impl.txt
report_timing -max_paths 300 -nworst 1 -unique_pins -file reports/paths_impl.txt
report_power -file reports/power_impl.txt
write_checkpoint -force top_routed.dcp
set wns [get_property SLACK [get_timing_paths -max_paths 1 -nworst 1 -setup]]
puts "RESULT period=$period lanes=$lanes bp=$bp wns=$wns fmax_mhz=[format %.1f [expr {1000.0 / ($period - $wns)}]]"
