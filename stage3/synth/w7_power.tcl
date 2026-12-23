# Apply only the solver's measured RTL activity to a matching routed image.
# Use after sim_w7_ddr.py --activity completes successfully.
set version [lindex $argv 0]
if {$version ni {ii2 window compact guard}} {error "Expected ii2, window, compact or guard"}
set root [file normalize [file join [file dirname [info script]] ../..]]
set sim [file join $root stage2 build w7_ddr_${version}_activity_sim]
set image [file join $root stage3 build img_w7_ddr_${version}_net]
set f [open [file join $sim xsim.log]]
set log [read $f]
close $f
if {![string match "*PASS W7 ACTIVITY*" $log] || [string match "*Fatal:*" $log]} {
    error "Missing successful reference comparison"
}
# XSim escapes generate-scope dots in SAIF names. Change just the DUT
# instance name, keeping all counters and subordinate paths intact.
set in [open [file join $sim scalar.saif]]
set mapped [file join $sim routed.saif]
set out [open $mapped w]
set header [read $in 1024]
set key "(INSTANCE  dut\n"
if {[string first $key $header] < 0} {error "Unexpected XSim hierarchy"}
puts -nonewline $out [string map [list $key "(INSTANCE  g_b\\.g_ddr\\.u_b\n"] $header]
fcopy $in $out
close $in
close $out
open_checkpoint [file join $image image_routed.dcp]
if {[llength [get_cells -quiet g_b.g_ddr.u_b]] != 1} {error "Wrong W7 netlist"}
read_saif -strip_path tb_lane_b_ddr -out_file [file join $sim unmatched.txt] $mapped
report_power -file [file join $image reports power_saif.txt]
report_power -advisory -file [file join $image reports power_advisory.txt]
close_design
