# Out-of-context synthesis, placement and routing of the diffusion unit (stage2/rtl/diffuse_unit.sv).
#
# Usage (from stage2/build/diffuse, after stage2/sim_diffuse.py wrote lane_model_pkg.sv):
#   vivado -mode batch -source <path>/synth_diffuse.tcl -tclargs <period_ns> <impl|synth|funcsim> <S> <NS> <NV> <C> <NT> [<HM>]
# funcsim: synthesis with -retiming (as the board image), then the netlist as Verilog (diffuse_unit_funcsim.v)
# for a gate-level run of tb_diffuse (stage2/sim_diffuse.py --netlist).
set period [lindex $argv 0]
set flow   [lindex $argv 1]
set S  [lindex $argv 2]
set NS [lindex $argv 3]
set NV [lindex $argv 4]
set C  [lindex $argv 5]
set NT [lindex $argv 6]
set HM [lindex $argv 7]
if {$HM == ""} { set HM $NS }
set retime [expr {$flow == "funcsim" ? "-retiming" : ""}]
if {[info exists ::env(SSA_NO_RETIMING)]} { set retime "" }   ;# A/B: the funcsim netlist without retiming
set here [file dirname [file normalize [info script]]]
set part xc7z045ffg900-2
set tag "S${S}_N${NS}_V${NV}_C${C}_T${NT}"
file mkdir reports_$tag

read_verilog -sv lane_model_pkg.sv
read_verilog -sv $here/rtl/diffuse_pkg.sv
read_verilog -sv $here/rtl/ssa_common.sv
read_verilog -sv $here/rtl/diffuse_unit.sv
set fx [open ooc.xdc w]
puts $fx "create_clock -name clk -period $period \[get_ports clk\]"
close $fx
read_xdc ooc.xdc
synth_design -top diffuse_unit -part $part -mode out_of_context -flatten_hierarchy rebuilt {*}$retime \
    -generic S=$S -generic NS=$NS -generic NV=$NV -generic C=$C -generic NT=$NT -generic HM=$HM
source $here/check_ram_we.tcl
source $here/check_sampler_synth.tcl
report_utilization -file reports_$tag/util_synth.txt
report_utilization -hierarchical -hierarchical_depth 3 -file reports_$tag/util_synth_hier.txt
if {$flow == "funcsim"} {
    write_verilog -mode funcsim -force diffuse_unit_funcsim.v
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
