# Netlist check, sourced after synth_design: no block RAM may write on every cycle.
# A RAMB whose write enables are all tied high writes (new ? data : its own earlier read); Vivado
# built t_mem/st_mem that way once and a LOAD write racing the read was undone (stage2/rtl/lane_a.sv).
set bad 0
foreach c [get_cells -hier -filter {REF_NAME =~ RAMB*}] {
    set we [get_pins -quiet $c/WEBWE[0]]
    if {$we eq ""} continue
    set n [get_nets -quiet -of $we]
    if {[get_property -quiet TYPE $n] eq "POWER" || [string match "*<const1>" $n]} {
        puts "RAM_WE_TIED_HIGH $c"
        incr bad
    }
}
puts "RAM_WE_CHECK bad=$bad"
if {$bad} { error "$bad block RAMs write on every cycle (see RAM_WE_TIED_HIGH)" }
