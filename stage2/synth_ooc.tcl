# Out-of-context synthesis, placement and routing of one Design A lane on the ZC706 part.
#
# Usage (from a build directory holding the generated lane_model_pkg.sv):
#   vivado -mode batch -source <path>/synth_ooc.tcl -tclargs <period_ns> [synth|impl] [lane_a|lane_b_rate|lane_b_select|lane_b_counts]
# Writes reports/: utilization (hierarchical), timing summary, DSP/BRAM use.

set period [lindex $argv 0]
set flow   [lindex $argv 1]
set top [lindex $argv 2]
if {$top == ""} { set top lane_a }
if {$top ni {lane_a lane_b_rate lane_b_select lane_b_counts}} { error "unknown lane top" }
if {$period == ""} { set period 5.0 }
if {$flow == ""}   { set flow impl }
set here [file dirname [file normalize [info script]]]
set part xc7z045ffg900-2
file mkdir reports

read_verilog -sv lane_model_pkg.sv
read_verilog -sv $here/rtl/ssa_common.sv
read_verilog -sv $here/rtl/${top}.sv

# the clock constraint goes in before synthesis, so synthesis is timing-driven
set fx [open ooc.xdc w]
puts $fx "create_clock -name clk -period $period \[get_ports clk\]"
close $fx
read_xdc ooc.xdc

# OOC: no I/O buffers; ports are internal nets in a real design
synth_design -top $top -part $part -mode out_of_context -flatten_hierarchy rebuilt -retiming
report_utilization -file reports/util_synth.txt
report_utilization -hierarchical -hierarchical_depth 3 -file reports/util_synth_hier.txt
report_timing_summary -file reports/timing_synth.txt

if {$flow == "impl"} {
    opt_design
    place_design
    phys_opt_design
    route_design
    report_utilization -file reports/util_impl.txt
    report_timing_summary -max_paths 20 -file reports/timing_impl.txt
    report_timing -max_paths 300 -nworst 1 -unique_pins -file reports/paths_impl.txt
    report_power -file reports/power_impl.txt
}
set wns [get_property SLACK [get_timing_paths -max_paths 1 -nworst 1 -setup]]
puts "RESULT period=$period wns=$wns fmax_mhz=[format %.1f [expr {1000.0 / ($period - $wns)}]]"
