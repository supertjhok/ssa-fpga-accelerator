# R3 cost study (docs/board_tier1.md §6): out-of-context synthesis, placement and routing of one
# rational propensity unit (rtl/rat_unit.sv) on the ZC706 part, with its inputs and outputs
# registered so the unit's own paths are timed.
#
# Usage (from a build directory holding a generated lane_model_pkg.sv, for the reciprocal tables):
#   vivado -mode batch -source <path>/synth_rat.tcl -tclargs <period_ns>
set period [lindex $argv 0]
if {$period == ""} { set period 5.0 }
set here [file dirname [file normalize [info script]]]
set part xc7z045ffg900-2
file mkdir reports
read_verilog -sv lane_model_pkg.sv
read_verilog -sv $here/rtl/ssa_common.sv
read_verilog -sv $here/rtl/rat_unit.sv
set fx [open ooc.xdc w]
puts $fx "create_clock -name clk -period $period \[get_ports clk\]"
close $fx
read_xdc ooc.xdc
synth_design -top rat_unit -part $part -mode out_of_context -flatten_hierarchy rebuilt -retiming
report_utilization -file reports/util_synth.txt
opt_design
place_design
phys_opt_design
route_design
report_utilization -file reports/util_impl.txt
report_utilization -hierarchical -hierarchical_depth 2 -file reports/util_impl_hier.txt
report_timing_summary -max_paths 10 -file reports/timing_impl.txt
set wns [get_property SLACK [get_timing_paths -max_paths 1 -nworst 1 -setup]]
puts "RESULT period=$period wns=$wns fmax_mhz=[format %.1f [expr {1000.0 / ($period - $wns)}]]"
