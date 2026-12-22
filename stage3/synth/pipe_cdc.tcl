# Constrain both Gray pointers within a single 200 MHz clock interval.
# Find the launching registers through connectivity. Synthesis can merge
# a pointer's high bit with the corresponding binary counter register.
foreach dst {req_meta res_meta} {
    set to [get_cells -hier -filter "NAME =~ u_bridge/*${dst}_reg* && IS_SEQUENTIAL"]
    set data_pins [get_pins -of_objects $to -filter {REF_PIN_NAME == D}]
    set drivers [all_fanin -flat -startpoints_only -only_cells -to $data_pins]
    puts "W7_PIPE_CDC from=$drivers to=$to"
    if {[llength $drivers] != 3 || [llength $to] != 3} {error "Missing MIG $dst pointer"}
    set_bus_skew -from $drivers -to $to 4.000
}
