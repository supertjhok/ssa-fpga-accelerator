# Every W7 state and model memory must retain its data between commands.
# Check both ports after optimization. A constant WE is safe if the port
# enable is gated. A constant WE and a constant enable are not.
set w7_masses [get_cells -quiet -hier -filter {REF_NAME =~ RAMB* && NAME =~ *u_b/masses*}]
set w7_nodes [get_cells -quiet -hier -filter {REF_NAME =~ RAMB* && NAME =~ *u_b/sel/*}]
if {[info exists paged_select] && $paged_select} {
    if {$paged_select >= 4} {
        set w7_nodes [get_cells -quiet -hier -filter {REF_NAME =~ RAMB* && NAME =~ *u_b/*sel/*}]
        set w7_masses [get_cells -quiet -hier -filter {REF_NAME =~ RAMB* && NAME =~ *u_b/*masses*}]
        if {[llength $w7_masses] < 8*$paged_select} {error "Missing DDR cache mass RAMs"}
    }
    if {[llength $w7_nodes] < 12*$paged_select} { error "Missing resident selector RAMs" }
} elseif {![llength $w7_masses]} { error "No W7 mass RAMs found for port checks" }
set w7_shared [get_cells -quiet -hier -filter {REF_NAME =~ RAMB* && NAME =~ *g_tables*}]
set w7_slots [get_cells -quiet -hier -filter {REF_NAME =~ RAMB* && (NAME =~ *u_b/streams* || NAME =~ *u_b/times*)}]
set w7_all [get_cells -quiet -hier -filter {REF_NAME =~ RAMB* && (NAME =~ *u_b/* || NAME =~ *g_tables*)}]
set w7_bad 0
foreach cell $w7_all {
    foreach {en we} {ENARDEN WEA ENBWREN WEBWE} {
        set enable [get_nets -quiet -of_objects [get_pins $cell/$en]]
        if {[get_property TYPE $enable] ne "POWER"} continue
        foreach pin [get_pins -quiet $cell/$we*] {
            set bitnet [get_nets -quiet -of_objects $pin]
            if {[get_property -quiet TYPE $bitnet] eq "POWER"} {
                puts "W7_RAM_ALWAYS_WRITING $pin"
                incr w7_bad
                break
            }
        }
    }
}
puts "W7_RAM_CHECK masses=[llength $w7_masses] selector=[llength $w7_nodes] shared=[llength $w7_shared] slots=[llength $w7_slots] checked=[llength $w7_all] bad=$w7_bad"
if {[info exists share_tables] && $share_tables && ![llength $w7_shared]} {
    error "Missing W7 shared table RAMs"
}
if {$w7_bad} { error "W7 RAM writes on every clock. Check write port inference." }
if {[llength $w7_slots]} { error "W7 slot times and RNG streams must use distributed RAM." }
if {(![info exists paged_select] || !$paged_select) && [info exists lanes] && [llength $w7_masses] < 8*$lanes} {
    error "Incomplete W7 mass RAM coverage for $lanes lanes"
}
