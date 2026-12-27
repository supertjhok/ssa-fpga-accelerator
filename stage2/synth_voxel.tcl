# Out-of-context synthesis, placement and routing of the voxel-slot lane (stage2/rtl/voxel_lane.sv: lane_a
# + the diffusion unit). From a directory holding lane_model_pkg.sv (a configurable lane, K_SLOTS = 64),
# e.g. stage2/build/voxel/full1e3_16x16 after stage2/sim_voxel.py --case full1e3 --size 16 16.
#
# Usage:
#   vivado -mode batch -source <path>/synth_voxel.tcl -tclargs <period_ns> <impl|synth|funcsim> <S> <C> <NT>
# funcsim: synthesis, then the netlist as Verilog (voxel_lane_funcsim.v) for a gate-level run of tb_voxel
# (stage2/sim_voxel.py --netlist).
set period [lindex $argv 0]
set flow   [lindex $argv 1]
set S  [lindex $argv 2]
set C  [lindex $argv 3]
set NT [lindex $argv 4]
set here [file dirname [file normalize [info script]]]
set part xc7z045ffg900-2
set tag "voxel_S${S}_C${C}_T${NT}"
file mkdir reports_$tag

read_verilog -sv lane_model_pkg.sv
read_verilog -sv $here/rtl/diffuse_pkg.sv
read_verilog -sv $here/rtl/ssa_common.sv
read_verilog -sv $here/rtl/rate_table.sv
read_verilog -sv $here/rtl/lane_a.sv
read_verilog -sv $here/rtl/diffuse_unit.sv
read_verilog -sv $here/rtl/voxel_lane.sv
set fx [open ooc.xdc w]
puts $fx "create_clock -name clk -period $period \[get_ports clk\]"
close $fx
read_xdc ooc.xdc
synth_design -top voxel_lane -part $part -mode out_of_context -flatten_hierarchy rebuilt -retiming \
    -generic S=$S -generic C=$C -generic NT=$NT
source $here/check_ram_we.tcl
source $here/check_sampler_synth.tcl
report_utilization -file reports_$tag/util_synth.txt
report_utilization -hierarchical -hierarchical_depth 3 -file reports_$tag/util_synth_hier.txt
if {$flow == "funcsim"} {
    write_verilog -mode funcsim -force voxel_lane_funcsim.v
}
if {$flow == "impl"} {
    opt_design
    place_design
    phys_opt_design
    route_design
    report_utilization -file reports_$tag/util_impl.txt
    report_utilization -hierarchical -hierarchical_depth 3 -file reports_$tag/util_impl_hier.txt
    report_timing_summary -max_paths 20 -file reports_$tag/timing_impl.txt
    report_timing -max_paths 50 -nworst 1 -unique_pins -file reports_$tag/paths_impl.txt
    report_power -file reports_$tag/power_impl.txt
}
set wns [get_property SLACK [get_timing_paths -max_paths 1 -nworst 1 -setup]]
puts "RESULT $tag period=$period wns=$wns fmax_mhz=[format %.1f [expr {1000.0 / ($period - $wns)}]]"
